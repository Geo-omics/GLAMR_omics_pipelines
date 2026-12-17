# KEGG module completeness for metagenomic bins
#
# Runs the EBI kegg-pathways-completeness-tool (`give_completeness`) over the KOs of each
# bin in a sample, and over the sample's whole gene complement for a community profile.
#
# File-based throughout -- no database, no connection, no credentials. The single entry
# point is sample_pathway_completeness_files(): KOs from kofamscan or eggNOG, bins from
# contig_bins.rds, both files that binning and annotation already produce.
#
# An earlier version carried a parallel postgres front end reading the
# kofam_scan_signif_anvio matview. It was never used by the workflow and has been
# removed, along with its DBI dependency and hardcoded connection details.
#
# KO sources differ materially, so results from the two are NOT interchangeable, and
# ko_source records which was used:
#   kofam   one KO per gene via the anvi'o relaxed-threshold heuristic. Conservative:
#           its adaptive HMM cutoffs lose real calls in paralog-rich families, e.g. no
#           Dolichospermum bin in set_35 gets all three nifHDK subunits.
#   eggnog  KEGG_ko as emapper called it, no score heuristic. ~1.6x more bin-KO pairs
#           and ~2x more modules at >=75% completeness per bin.
#
# Sample is the unit of work. One annotation parse serves every bin plus the community
# profile, and one give_completeness process handles a whole batch of bins (mean 742
# bins/sample over 1793 production runs), so graphs.pkl is unpickled once per batch.
#
# Cost, measured rather than assumed: ~7.3s per bin, regressed over those 1793 runs and
# flat across bin-count deciles (8.0-9.9 s/bin), with no meaningful per-sample fixed
# term -- the R side is 35-45s of a multi-thousand-second job. Nearly all of it is
# give_completeness's calculate_percentage -> finding_paths, a per-bin per-module
# path-metric loop in pure Python (95% of a cProfile run).
#
# Things that look like levers and are not, so they are not worth retrying:
#   - the per-bin copy.deepcopy of all 573 module graphs is 0.032s, not the ~2.6s an
#     earlier version of this comment claimed
#   - enumerating every path in all 573 graphs is 0.16s
#   - subsetting graphs.pkl to 200 modules via -g/-t buys only 1.17x
#   - deduplicating identical bin KO sets buys nothing: 878 bins -> 872 distinct sets,
#     because the six binners differ by a contig or two
# Bins with more KOs do cost more, by reaching more modules. The only real lever is
# concurrency: single-threaded by nature, so scale with more concurrent samples, which
# in practice means keeping the rule's mem_mb declaration honest.
#
# The functions are single-threaded and side-effect-free -- they write only inside their
# own temp dir and never share a database connection -- so they are safe to call from a
# mirai daemon. Parallelism belongs in the caller; the Snakemake rule runs threads: 1 and
# parallelises across samples instead. For an interactive bulk run:
#
#   library(mirai)
#   daemons(parallel::detectCores() - 2)
#   everywhere({
#     source("/nfs/turbo/lsa-kiledal/GLAMR/code/kegg_completeness_funcs.R")
#   })
#   res <- mirai_map(.x = tibble(sample = sample_list),
#                    .f = \(sample) sample_pathway_completeness_files(
#                           sample, kofam_path = ..., contig_bins_path = ...))[]
#   daemons(0)
#
# Requires only the `kegg-pathways-completeness` conda env:
#   config/conda_yaml/kegg_pathways_completeness.yaml
# find_give_completeness() resolves the executable; nothing else needs setting up.

library(dplyr)
library(tidyr)
library(readr)
library(vroom)
library(stringr)
library(purrr)
library(tibble)
library(withr)


# Executable -----------------------------------------------------------------

give_completeness_default_path <- "/nfs/turbo/lsa-kiledal/GLAMR/micromamba/envs/kegg_pathways_completeness/bin/give_completeness"

# Resolve the give_completeness executable: explicit argument, then the
# GIVE_COMPLETENESS environment variable, then PATH, then the shared conda env.
# Resolve this once in the parent session and pass the result into daemons --
# Sys.which() inside a mirai daemon can see a different PATH.
find_give_completeness <- function(path = NULL){

  cached <- getOption("glamr.give_completeness")
  if (is.null(path) && !is.null(cached)) return(cached)

  candidates <- c(path,
                  Sys.getenv("GIVE_COMPLETENESS", unset = NA_character_),
                  unname(Sys.which("give_completeness")),
                  give_completeness_default_path) %>%
    discard(~ is.na(.x) || .x == "")

  found <- candidates %>% keep(~ file.access(.x, mode = 1) == 0)

  if (length(found) == 0) {
    stop(str_glue("give_completeness not found (tried: {paste(candidates, collapse = ', ')}). ",
                  "Create the env from config/conda_yaml/kegg_pathways_completeness.yaml, ",
                  "or set the GIVE_COMPLETENESS environment variable."))
  }

  exe <- normalizePath(found[1])
  options(glamr.give_completeness = exe)
  exe
}

give_completeness_version <- function(exe = find_give_completeness()){
  cached <- getOption("glamr.give_completeness_version")
  if (!is.null(cached) && identical(attr(cached, "exe"), exe)) return(as.character(cached))

  out <- suppressWarnings(system2(exe, "--version", stdout = TRUE, stderr = TRUE))
  version <- if (!is.null(attr(out, "status"))) NA_character_
             else str_squish(paste(out, collapse = " "))

  options(glamr.give_completeness_version = structure(version, exe = exe))
  version
}

# Layer 1: read KOs from the annotation files --------------------------------
#
# Reads the per-sample files that binning and annotation already produce, so the
# workflow is runnable by anyone without a GLAMR database.
#
# There was once a parallel postgres path reading the kofam_scan_signif_anvio matview.
# It is gone, and the file numbers were the more faithful ones anyway: postgres
# `kofam_scan` holds only ~14% of the raw kofamscan rows (cleaned up to the top-5 hits
# per gene where sig OR e_value < 0.01, see code/postgres.Rmd:1586-1598) and the matview
# was built on that reduced table, so applying the heuristic to the raw file yields ~2%
# more bin-KO pairs. Raw kofamscan output is what the heuristic was designed for.

# The anvi'o relaxed-threshold heuristic. Expects the raw
# `exec_annotation --format=detail-tsv` columns.
# Keeps one row per gene. Expects the raw `exec_annotation --format=detail-tsv` columns.
kofam_anvio_filter <- function(raw){
  raw %>%
    mutate(sig = !is.na(sig) & sig == "*",
           mod_threshold = 0.5 * thrshld) %>%
    filter(!is.na(ko), score > mod_threshold, e_value < 1e-5) %>%
    # arrange + distinct rather than group_by + slice_max: identical output, ~13x faster
    # (0.65s vs 8.3s on a 2.2M-row sample), which is what keeps this competitive with SQL.
    arrange(gene, ko, desc(score)) %>%
    distinct(gene, ko, .keep_all = TRUE) %>%
    group_by(gene) %>%
    mutate(n_relaxed_hits = n()) %>%
    filter(n_relaxed_hits == 1 | any(sig)) %>%
    ungroup() %>%
    arrange(gene, desc(thrshld)) %>%
    distinct(gene, .keep_all = TRUE)
}

read_kofam_results <- function(path){
  vroom::vroom(path, delim = "\t", skip = 2,
               col_names = c("sig", "gene", "ko", "thrshld", "score", "e_value", "ko_def"),
               # ko_def is the widest column and is never used; skipping it roughly halves
               # the parse. The two leading '#' header lines are skipped above.
               col_types = vroom::cols(sig = vroom::col_character(),
                                       gene = vroom::col_character(),
                                       ko = vroom::col_character(),
                                       thrshld = vroom::col_double(),
                                       score = vroom::col_double(),
                                       e_value = vroom::col_double(),
                                       ko_def = vroom::col_skip()),
               progress = FALSE)
}

# eggNOG needs no score heuristic -- emapper has already made the call -- so this is
# just a parse. KEGG_ko is comma-separated and emapper-2 prefixes "ko:"; both are handled
# exactly as build_anvio_enzymes_txt.R does, so the two pipelines see identical KOs.
# NB: comment = "##" and not "#": the header line is "#query", and prodigal gene names
# themselves contain " # ".
read_eggnog_kos <- function(path){
  read_tsv(path, comment = "##", col_types = cols(.default = col_character()),
           quote = "", na = character(), progress = FALSE) %>%
    select(gene = `#query`, ko = KEGG_ko) %>%
    filter(!is.na(ko), ko != "-", ko != "") %>%
    separate_longer_delim(ko, ",") %>%
    mutate(ko = str_remove(ko, "^ko:")) %>%
    filter(ko != "") %>%
    distinct(gene, ko)
}

# Bin -> KO table: tibble(sample, bin, ko),
# distinct on (bin, ko), with KO-free bins present as a single ko = NA row.
# Exactly one of kofam_path / eggnog_path must be supplied.
# Every KO call in the sample, keyed by contig. Kept separate from bin membership so
# one parse serves both the per-bin tables and the community profile -- re-reading a
# 1.3M-row eggNOG annotation per output costs more than the completeness run on a
# small sample. Contigs that belong to no bin are retained: the community profile
# needs them.
read_gene_kos <- function(kofam_path = NULL, eggnog_path = NULL){

  if (is.null(kofam_path) == is.null(eggnog_path)) {
    stop("supply exactly one of kofam_path or eggnog_path")
  }

  gene_kos <- if (!is.null(kofam_path)) {
    read_kofam_results(kofam_path) %>% kofam_anvio_filter() %>% select(gene, ko)
  } else {
    read_eggnog_kos(eggnog_path)
  }

  gene_kos %>%
    mutate(contig = str_remove(gene, "_[0-9]+$")) %>%
    distinct(contig, ko)
}

read_sample_kos <- function(kofam_path = NULL, contig_bins_path, sample, bins = NULL,
                            eggnog_path = NULL, gene_kos = NULL){

  if (is.null(gene_kos)) {
    gene_kos <- read_gene_kos(kofam_path = kofam_path, eggnog_path = eggnog_path)
  }

  # new_bin_name is a glue vector in contig_bins.rds; coerce so the output columns are
  # plain character and match the database path's types exactly.
  membership <- readRDS(contig_bins_path) %>%
    transmute(contig = as.character(contig), bin = as.character(new_bin_name)) %>%
    distinct()

  if (!is.null(bins)) membership <- membership %>% filter(bin %in% bins)

  # distinct() rather than the old group_by + n_distinct(n_genes): n_genes was computed
  # per (bin, ko) group and then dropped by every caller -- neither output table has
  # ever carried it -- and the grouped n_distinct was the costliest step here.
  membership %>%
    left_join(gene_kos, by = "contig", relationship = "many-to-many") %>%
    distinct(bin, ko) %>%
    mutate(sample = sample) %>%
    select(sample, bin, ko) %>%
    arrange(bin, ko)
}


# Layer 2: run give_completeness ---------------------------------------------

empty_completeness <- function(){
  tibble(bin = character(), module_accession = character(), completeness = double(),
         pathway_name = character(), pathway_class = character(),
         matching_ko = character(), missing_ko = character())
}

# One give_completeness invocation over a batch of groups.
# Returns list(completeness = tibble, error = NA_character_ or the failure message).
give_completeness_batch <- function(batch, exe, include_weights, tmp_root, verbose){

  work_dir <- withr::local_tempdir(pattern = "kegg_completeness_", tmpdir = tmp_root)
  in_tsv <- file.path(work_dir, "kos.tsv")

  # Long format: one group<TAB>ko pair per line. give_completeness reads column 1 as
  # the name and accumulates KOs across repeated names, so no reshaping is needed.
  write_tsv(batch, in_tsv, col_names = FALSE)

  args <- c("-i", in_tsv, "-o", work_dir, "-r", "batch", "-m")
  if (include_weights) args <- c(args, "-w")
  if (verbose) args <- c(args, "-v")

  out <- tryCatch(
    suppressWarnings(system2(exe, args = shQuote(args), stdout = TRUE, stderr = TRUE)),
    error = function(e) structure(conditionMessage(e), status = 1L))

  if (!is.null(attr(out, "status"))) {
    return(list(completeness = empty_completeness(),
                error = str_trunc(paste(tail(out, 20), collapse = " | "), 500)))
  }

  # Only the per-group file is meaningful. batch_pathways.tsv is completeness over the
  # union of every group's KOs, which in batch mode describes nothing -- ignore it.
  out_tsv <- file.path(work_dir, if (include_weights) "batch_contigs.with_weights.tsv"
                                 else "batch_contigs.tsv")

  if (!file.exists(out_tsv) || file.size(out_tsv) == 0) {
    return(list(completeness = empty_completeness(),
                error = str_glue("give_completeness produced no output ({basename(out_tsv)})")))
  }

  # lazy = FALSE matters: work_dir is deleted when this function returns, so the file
  # has to be read now rather than on first use. Naming the column types keeps
  # `completeness` numeric even in a batch where every value happens to be a whole number.
  completeness <- read_tsv(out_tsv, show_col_types = FALSE, lazy = FALSE,
                           col_types = cols(.default = col_character(),
                                            completeness = col_double())) %>%
    rename(bin = "contig")

  list(completeness = completeness, error = NA_character_)
}

# ko_table: long tibble with a group column and a KO column.
# Returns list(completeness, status) where status has one row per group in ko_table.
kegg_module_completeness <- function(ko_table, group_col = "bin", ko_col = "ko",
                                     exe = find_give_completeness(),
                                     batch_size = 500L,
                                     include_weights = FALSE,
                                     retry_singly = TRUE,
                                     tmp_root = Sys.getenv("TMPDIR", unset = tempdir()),
                                     verbose = FALSE){

  kos <- ko_table %>%
    select(bin = all_of(group_col), ko = all_of(ko_col)) %>%
    filter(!is.na(ko), !is.na(bin)) %>%
    distinct()

  if (nrow(kos) == 0) {
    return(list(completeness = empty_completeness(),
                status = tibble(bin = character(), status = character(),
                                n_kos = integer(), n_modules = integer(),
                                message = character())))
  }

  # A tab or newline in a group name would shift KOs into the name field, and two
  # identical names would be silently merged by give_completeness rather than erroring.
  # Both corrupt results without failing, so check rather than trust.
  groups <- unique(kos$bin)
  if (any(str_detect(groups, "[\t\r\n]"))) {
    stop("group names must not contain tabs or newlines")
  }

  batches <- split(groups, ceiling(seq_along(groups) / batch_size))

  # Split once instead of scanning the whole KO table per batch, and again per bin in
  # the retry path: with ~750 bins that filter() walked every row repeatedly.
  kos_by_bin <- split(kos, factor(kos$bin, levels = groups))

  results <- map(batches, function(batch_groups){
    batch <- bind_rows(kos_by_bin[batch_groups]) %>% arrange(bin, ko)
    res <- give_completeness_batch(batch, exe, include_weights, tmp_root, verbose)

    # One bad group shouldn't cost the whole batch, so isolate it by re-running singly.
    if (!is.na(res$error) && retry_singly && length(batch_groups) > 1) {
      singles <- map(batch_groups, function(g){
        single <- kos_by_bin[[g]] %>% arrange(ko)
        one <- give_completeness_batch(single, exe, include_weights, tmp_root, verbose)
        list(completeness = one$completeness,
             failed = tibble(bin = g, message = one$error) %>% filter(!is.na(message)))
      })
      return(list(completeness = map(singles, "completeness") %>% list_rbind(),
                  failed = map(singles, "failed") %>% list_rbind()))
    }

    list(completeness = res$completeness,
         failed = if (is.na(res$error)) tibble(bin = character(), message = character())
                  else tibble(bin = batch_groups, message = res$error))
  })

  completeness <- map(results, "completeness") %>% list_rbind()
  failed <- map(results, "failed") %>% list_rbind()

  status <- tibble(bin = groups) %>%
    left_join(count(kos, bin, name = "n_kos"), by = "bin") %>%
    left_join(count(completeness, bin, name = "n_modules"), by = "bin") %>%
    left_join(failed, by = "bin") %>%
    mutate(n_modules = replace_na(n_modules, 0L),
           status = case_when(!is.na(message) ~ "cli_error",
                              n_modules > 0   ~ "ok",
                              TRUE            ~ "no_modules")) %>%
    select(bin, status, n_kos, n_modules, message)

  list(completeness = completeness, status = status)
}


# Layer 2b: community profile ------------------------------------------------
#
# Completeness over every KO in the sample, binned or not. --input-list mode writes
# only the single pathways table, so this costs about one bin's worth of extra work.
#
# This deliberately does not go through bin membership: the community profile is the
# whole assembly's gene complement, whereas the bins describe the recovered fraction.
# (batch_pathways.tsv from the per-bin run is that narrower thing over one batch, which
# is why the per-bin path discards it.)
#
# How much the distinction buys depends on the bin set. With every binner's output kept,
# near enough every contig lands in some bin -- measured on samp_479, all 16323 sample
# KOs were also on binned contigs, so the two coincide. It matters when bins are a
# subset, e.g. dRep representatives only.
community_completeness <- function(kos, exe = find_give_completeness(),
                                   tmp_root = Sys.getenv("TMPDIR", unset = tempdir())){

  kos <- unique(kos[!is.na(kos) & nzchar(kos)])

  if (length(kos) == 0) {
    return(tibble(module_accession = character(), completeness = double(),
                  pathway_name = character(), pathway_class = character(),
                  matching_ko = character(), missing_ko = character()))
  }

  work_dir <- withr::local_tempdir(pattern = "kegg_community_", tmpdir = tmp_root)
  in_txt <- file.path(work_dir, "kos.txt")
  writeLines(paste(kos, collapse = ","), in_txt)

  out <- tryCatch(
    suppressWarnings(system2(exe, args = shQuote(c("-l", in_txt, "-o", work_dir,
                                                   "-r", "community")),
                             stdout = TRUE, stderr = TRUE)),
    error = function(e) structure(conditionMessage(e), status = 1L))

  if (!is.null(attr(out, "status"))) {
    stop("give_completeness failed on the community profile: ",
         str_trunc(paste(tail(out, 20), collapse = " | "), 500))
  }

  out_tsv <- file.path(work_dir, "community_pathways.tsv")
  if (!file.exists(out_tsv) || file.size(out_tsv) == 0) {
    stop("give_completeness produced no community output (community_pathways.tsv)")
  }

  read_tsv(out_tsv, show_col_types = FALSE, lazy = FALSE,
           col_types = cols(.default = col_character(), completeness = col_double()))
}


# Layer 3: entry points ------------------------------------------------------

# Shapes the give_completeness output and the per-bin status table.
# Every requested bin gets exactly one status row -- including bins absent from the
# membership table and bins whose contigs carried no significant KOs. That invariant is
# what lets a caller tell "never attempted" from "attempted, legitimately zero modules".
completeness_from_ko_table <- function(ko_table, sample_name, bins, ko_source,
                                       exe, batch_size, include_weights, tmp_root){

  # A bin with no KOs at all is present as a single row with ko = NA.
  requested <- if (is.null(bins)) unique(ko_table$bin) else bins
  tool_version <- give_completeness_version(exe)

  res <- kegg_module_completeness(ko_table %>% filter(!is.na(ko)),
                                  exe = exe, batch_size = batch_size,
                                  include_weights = include_weights,
                                  tmp_root = tmp_root)

  completeness <- res$completeness %>%
    mutate(sample = sample_name) %>%
    relocate(sample, bin)

  status <- tibble(bin = requested) %>%
    left_join(res$status, by = "bin") %>%
    mutate(sample = sample_name,
           n_kos = replace_na(n_kos, 0L),
           n_modules = replace_na(n_modules, 0L),
           status = case_when(!is.na(status) ~ status,
                              bin %in% ko_table$bin ~ "no_kos",
                              TRUE ~ "no_contigs"),
           ko_source = ko_source,
           tool_version = tool_version,
           run_at = Sys.time()) %>%
    select(sample, bin, status, n_kos, n_modules, ko_source, tool_version, run_at, message)

  list(completeness = completeness, status = status)
}

# File-based twin of the above -- no database. This is what the Snakemake rule calls.
sample_pathway_completeness_files <- function(sample, kofam_path = NULL, contig_bins_path,
                                              bins = NULL,
                                              eggnog_path = NULL,
                                              exe = find_give_completeness(),
                                              batch_size = 500L,
                                              include_weights = FALSE,
                                              tmp_root = Sys.getenv("TMPDIR", unset = tempdir())){

  sample_name <- sample

  # One parse, both products.
  gene_kos <- read_gene_kos(kofam_path = kofam_path, eggnog_path = eggnog_path)

  ko_table <- read_sample_kos(contig_bins_path = contig_bins_path, sample = sample_name,
                              bins = bins, gene_kos = gene_kos)

  # Record which annotation the KOs came from, not just a bare filename: eggNOG calls
  # ~2x more complete modules per bin than kofam, so results are not interchangeable.
  src <- if (!is.null(kofam_path)) paste0("kofam:", basename(kofam_path))
         else paste0("eggnog:", basename(eggnog_path))

  res <- completeness_from_ko_table(ko_table, sample_name, bins,
                                    ko_source = src,
                                    exe = exe, batch_size = batch_size,
                                    include_weights = include_weights, tmp_root = tmp_root)

  # The community profile covers the whole sample, so it is only meaningful when every
  # bin was requested; a bins = subset run describes those bins, not the community.
  res$community <- if (is.null(bins)) {
    community_completeness(gene_kos$ko, exe = exe, tmp_root = tmp_root) %>%
      mutate(sample = sample_name, ko_source = src) %>%
      relocate(sample)
  } else NULL

  res
}
