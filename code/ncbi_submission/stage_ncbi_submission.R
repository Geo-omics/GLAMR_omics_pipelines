#!/usr/bin/env Rscript
"Stage GLAMR samples (raw reads and MAGs) for submission to NCBI BioSample, SRA, and GenBank WGS.

Large files (reads and MAG FASTAs) are symlinked, never copied. The only real files written
are metadata tables (MIxS BioSample sheets, SRA metadata, genome batch tables), XML, and a README.

Usage:
  stage_ncbi_submission.R (--project SETS | --samples FILE) [options]
  stage_ncbi_submission.R (-h | --help)

Sample selection options:
  --project SETS              Comma-separated GLAMR projects (StudyID, e.g. set_122,set_88). Matches samples whose
                              StudyID is in the list or that are linked under data/projects/{project}/.
  --samples FILE              File with one GLAMR SampleID (samp_N) per line, or a TSV with a SampleID column.
  --types TYPES               Sample types to include [default: metagenome,metatranscriptome,amplicon]
  --include-submitted         Also stage samples that already have SRA accessions (excluded by default).

Output options:
  --outdir DIR                Staging directory (default: data/ncbi_submissions/NAME_YYYYMMDD)
  --name NAME                 Name used for the default outdir (default: project list, or 'custom').

Submission options:
  --bioproject ACC            BioProject accession for all samples (default: glamr_datasets.NCBI_BioProject / ProjectID).
  --biosample-accessions FILE NCBI BioSample attributes report (or any TSV with sample_name + accession columns) from
                              an earlier BioSample submission. Fills biosample accessions (e.g. MAG derived_from).
  --release-date DATE         Hold data until this date (YYYY-MM-DD). Default: release when processed.

MAG options:
  --mags                      Also stage dRep MAGs from metagenome samples.
  --min-complete PCT          Minimum CheckM completeness [default: 50]
  --max-contam PCT            Maximum CheckM contamination (exclusive) [default: 10]

Other options:
  --xml                       Write submission.xml files for programmatic (UI-less) submission.
  --md5                       Compute md5 checksums of staged files (reads through symlinks).
  --threads N                 Threads for md5 and FASTQ header checks [default: 4]
  --metadata-source SRC       postgres or xlsx [default: postgres]
  --glamr-dir DIR             GLAMR root [default: /nfs/turbo/lsa-kiledal/GLAMR]
  --env-file FILE             NCBI submitter settings [default: ~/.ncbi_submission.env]
  -h --help                   Show this help.

Examples:
  # metagenomes + metatranscriptomes + MAGs for one project, default location
  stage_ncbi_submission.R --project set_122 --mags --xml

  # arbitrary samples, arbitrary staging location
  stage_ncbi_submission.R --samples my_samples.txt --outdir /nfs/turbo/lsa-kiledal/ncbi_stage/erie_2024
" -> doc

suppressPackageStartupMessages({
  library(tidyverse)
  library(glue)
  library(xml2)
})

options(warn = 1)
opt <- docopt::docopt(doc)

glamr_dir <- normalizePath(opt$glamr_dir)
conf_dir  <- file.path(glamr_dir, "config/ncbi_submission")
today     <- format(Sys.Date(), "%Y%m%d")
types     <- str_split_1(opt$types, ",") %>% str_trim()
min_compl <- as.numeric(opt$min_complete)
max_contam <- as.numeric(opt$max_contam)
threads   <- as.integer(opt$threads)

msg <- function(...) message(glue(..., .envir = parent.frame()))

na_vals <- c("", "NA", "NF", "na", "N/A", "n/a", "nan", "NaN", "NULL")
clean_chr <- function(x) { x <- str_squish(as.character(x)); if_else(x %in% na_vals, NA_character_, x) }

# ---------------------------------------------------------------------------------------------------------------
# Settings for the NCBI submitter (only needed for --xml; never stored in the repo)
# ---------------------------------------------------------------------------------------------------------------
read_env_file <- function(fp) {
  fp <- path.expand(fp)
  if (!file.exists(fp)) return(list())
  l <- read_lines(fp) %>% str_subset("^\\s*[A-Za-z_][A-Za-z0-9_]*=") %>% str_remove("^\\s*export\\s+")
  kv <- str_split_fixed(l, "=", 2)
  vals <- str_remove_all(str_trim(kv[, 2]), "^['\"]|['\"]$")
  as.list(set_names(vals, kv[, 1]))
}
ncbi_env <- read_env_file(opt$env_file)
env_get <- function(key, default = NA_character_) {
  v <- Sys.getenv(key, unset = NA)
  if (is.na(v)) v <- ncbi_env[[key]] %||% default
  v
}

# ---------------------------------------------------------------------------------------------------------------
# Load configuration tables
# ---------------------------------------------------------------------------------------------------------------
pkg_attrs   <- read_tsv(file.path(conf_dir, "biosample_package_attributes.tsv"), col_types = cols(.default = "c"))
field_map   <- read_tsv(file.path(conf_dir, "mixs_field_map.tsv"), col_types = cols(.default = "c"))
org_map     <- read_tsv(file.path(conf_dir, "organism_map.tsv"), col_types = cols(.default = "c")) %>%
  mutate(priority = as.numeric(priority), host_associated = as.logical(host_associated)) %>% arrange(priority)
geo_map     <- read_tsv(file.path(conf_dir, "geo_loc_map.tsv"), col_types = cols(.default = "c")) %>%
  mutate(glamr_geo_loc_name = str_squish(glamr_geo_loc_name))
instr_map   <- read_tsv(file.path(conf_dir, "instrument_map.tsv"), col_types = cols(.default = "c"))

# ---------------------------------------------------------------------------------------------------------------
# Load GLAMR metadata
# ---------------------------------------------------------------------------------------------------------------
xlsx_fp <- file.path(glamr_dir, "import/Great_Lakes_Omics_Datasets.xlsx")

load_postgres <- function() {
  pw <- Sys.getenv("GLAMR_PG_PASSWORD", unset = NA)
  pw_file <- path.expand("~/GLAMR/.secrets/glamr_pg_password")
  if (is.na(pw) && file.exists(pw_file)) pw <- read_lines(pw_file, n_max = 1) %>% str_trim()
  args <- list(RPostgres::Postgres(),
               dbname = Sys.getenv("GLAMR_PG_DB", "glamr_data"),
               host   = Sys.getenv("GLAMR_PG_HOST", "cayman.earth.lsa.umich.edu"),
               port   = Sys.getenv("GLAMR_PG_PORT", "5432"),
               user   = Sys.getenv("GLAMR_PG_USER", "glamr_admin"))
  if (!is.na(pw)) args$password <- pw   # otherwise libpq falls back to PGPASSWORD / ~/.pgpass
  pg <- do.call(DBI::dbConnect, args)
  on.exit(DBI::dbDisconnect(pg))
  list(samples  = DBI::dbReadTable(pg, "glamr_samples", check.names = FALSE) %>% as_tibble(.name_repair = make.unique),
       datasets = DBI::dbReadTable(pg, "glamr_datasets", check.names = FALSE) %>% as_tibble(.name_repair = make.unique))
}

load_xlsx <- function() {
  # same join as code/postgres.Rmd
  bios <- readxl::read_excel(xlsx_fp, sheet = "samples", guess_max = 3000, col_types = "text")
  seqs <- readxl::read_excel(xlsx_fp, sheet = "sequencing", guess_max = 3000, col_types = "text")
  studies <- readxl::read_excel(xlsx_fp, sheet = "studiesdatasets", range = "A1:V1000", col_types = "text")
  samples <- seqs %>%
    select(SampleID = SeqSampleID, BioSampleID, sample_type, `SRA accession`, `NCBI Biosample`,
           sequencing_type, amplicon_target, F_primer, R_primer) %>%
    left_join(bios %>% rename(BioSampleID = SampleID), by = "BioSampleID") %>%
    filter(!is.na(SampleID))
  list(samples = samples, datasets = studies %>% filter(!is.na(dataset)))
}

meta <- if (opt$metadata_source == "xlsx") load_xlsx() else {
  tryCatch(load_postgres(), error = function(e) {
    msg("Postgres connection failed ({conditionMessage(e)}); falling back to {xlsx_fp}")
    load_xlsx()
  })
}

samples_all <- meta$samples %>%
  select(-matches("^\\.\\.\\.\\d+$")) %>%
  mutate(across(everything(), clean_chr)) %>%
  distinct(SampleID, .keep_all = TRUE)
datasets <- meta$datasets %>% mutate(across(everything(), clean_chr))

primers <- if (file.exists(xlsx_fp)) {
  tryCatch(readxl::read_excel(xlsx_fp, sheet = "primer_name_and_sequences", col_types = "text") %>%
             filter(!is.na(primer_name), !is.na(primer_sequence)) %>%
             distinct(primer_name, .keep_all = TRUE) %>% select(primer_name, primer_sequence),
           error = function(e) tibble(primer_name = character(), primer_sequence = character()))
} else tibble(primer_name = character(), primer_sequence = character())

imported <- file.path(glamr_dir, "data/imported_samples.tsv") %>%
  { if (file.exists(.)) suppressWarnings(read_tsv(., col_types = cols(.default = "c"), col_select = c(SampleID, imported_from))) else tibble(SampleID = character(), imported_from = character()) } %>%
  group_by(SampleID) %>% summarise(imported_from = paste(unique(na.omit(imported_from)), collapse = ";"), .groups = "drop")

# ---------------------------------------------------------------------------------------------------------------
# Select samples
# ---------------------------------------------------------------------------------------------------------------
if (!is.null(opt$project)) {
  projects <- str_split_1(opt$project, ",") %>% str_trim()
  linked <- map_dfr(projects, function(p) {
    dirs <- Sys.glob(file.path(glamr_dir, "data/projects", p, "*s", "*"))
    tibble(SampleID = basename(dirs), linked_project = p)
  })
  selected <- samples_all %>%
    filter(StudyID %in% projects | SampleID %in% linked$SampleID) %>%
    pull(SampleID)
  run_name <- opt$name %||% paste(projects, collapse = "_")
} else {
  sf <- read_lines(opt$samples)
  selected <- if (str_detect(sf[1], "\t") && "SampleID" %in% str_split_1(sf[1], "\t")) {
    read_tsv(opt$samples, col_types = cols(.default = "c"))$SampleID
  } else str_trim(sf) %>% discard(~ .x == "" | str_starts(.x, "#"))
  run_name <- opt$name %||% "custom"
  missing_ids <- setdiff(selected, samples_all$SampleID)
  if (length(missing_ids)) msg("WARNING: {length(missing_ids)} sample IDs not found in GLAMR metadata: {paste(head(missing_ids, 10), collapse = ', ')}")
}

outdir <- opt$outdir %||% file.path(glamr_dir, "data/ncbi_submissions", glue("{run_name}_{today}"))
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
outdir <- normalizePath(outdir)
msg("Staging {length(selected)} candidate samples in {outdir}")

# ---------------------------------------------------------------------------------------------------------------
# Helpers for value formatting
# ---------------------------------------------------------------------------------------------------------------
numeric_like <- function(x) str_detect(x %|% "", "^[<>~]?\\s*-?[0-9]*\\.?[0-9]+(\\s*-\\s*[0-9]*\\.?[0-9]+)?$")
`%|%` <- function(x, y) if_else(is.na(x), y, x)

with_unit <- function(x, unit) {
  x <- clean_chr(x)
  if_else(!is.na(x) & !is.na(unit) & unit != "" & numeric_like(x), paste(x, unit), x)
}

format_lat_lon <- function(lat, lon) {
  lat <- suppressWarnings(as.numeric(lat)); lon <- suppressWarnings(as.numeric(lon))
  if_else(is.na(lat) | is.na(lon), NA_character_,
          sprintf("%.6f %s %.6f %s", abs(lat), if_else(lat >= 0, "N", "S"), abs(lon), if_else(lon >= 0, "E", "W")) %>%
            str_replace_all("0+ ", " ") %>% str_replace_all("\\. ", " "))
}

# ISO 8601 date (day/month/year precision as available). Times are dropped because GLAMR does not
# record time zones and NCBI requires UTC times.
format_date <- function(x) {
  x <- clean_chr(x)
  case_when(
    is.na(x) ~ NA_character_,
    str_detect(x, "^\\d{4}-\\d{2}-\\d{2}") ~ str_sub(x, 1, 10),
    str_detect(x, "^\\d{4}-\\d{2}$") ~ x,
    str_detect(x, "^\\d{4}$") ~ x,
    str_detect(x, "^\\d{4}/\\d{1,2}/\\d{1,2}") ~ format(as.Date(x, "%Y/%m/%d")),
    str_detect(x, "^\\d{1,2}/\\d{1,2}/\\d{4}") ~ format(as.Date(x, "%m/%d/%Y")),
    TRUE ~ x)
}

first_match <- function(values, patterns) {
  # index of first regex in patterns matching each value (NA pattern = wildcard)
  map_int(values, function(v) {
    hit <- which(map_lgl(patterns, ~ is.na(.x) || (!is.na(v) && str_detect(v, regex(.x, ignore_case = TRUE)))))
    if (length(hit)) hit[1] else NA_integer_
  })
}

assign_env <- function(df) {
  idx <- pmap_int(list(df$env_medium, df$geo_loc_name, df$SampleID, df$StudyID), function(med, geo, sid, study) {
    for (i in seq_len(nrow(org_map))) {
      r <- org_map[i, ]
      ok_med  <- is.na(r$env_medium_regex)  || (!is.na(med) && str_detect(med, regex(r$env_medium_regex, ignore_case = TRUE)))
      ok_geo  <- is.na(r$geo_loc_regex)     || (!is.na(geo) && str_detect(geo, r$geo_loc_regex))
      ok_sid  <- is.na(r$sample_id_regex)   || str_detect(paste(sid, study), r$sample_id_regex)
      if (ok_med && ok_geo && ok_sid) return(i)
    }
    nrow(org_map)
  })
  df %>% mutate(env_package = org_map$env_package[idx],
                organism = org_map$organism[idx],
                host_associated = org_map$host_associated[idx],
                env_rule_fallback = org_map$priority[idx] == max(org_map$priority))
}

sample_dir_of <- function(type, id) file.path(glamr_dir, "data/omics", paste0(type, "s"), id)

# ---------------------------------------------------------------------------------------------------------------
# Per-sample audit
# ---------------------------------------------------------------------------------------------------------------
sel <- samples_all %>%
  filter(SampleID %in% selected) %>%
  left_join(imported, by = "SampleID") %>%
  mutate(
    sample_dir = sample_dir_of(sample_type, SampleID),
    dir_exists = dir.exists(sample_dir),
    reads_dir = file.path(sample_dir, "reads"),
    raw_fwd = file.path(reads_dir, "raw_fwd_reads.fastq.gz"),
    raw_rev = file.path(reads_dir, "raw_rev_reads.fastq.gz"),
    raw_single = file.path(reads_dir, "raw_single_reads.fastq.gz"),
    has_fwd = file.exists(raw_fwd), has_rev = file.exists(raw_rev), has_single = file.exists(raw_single),
    # long reads (used only when no short reads exist; short reads take precedence)
    long_reads = map_chr(reads_dir, function(d) {
      f <- file.path(d, c("pacbio-hifi_reads.fastq.gz", "pacbio_raw_reads.fastq.gz", "nanopore.fastq.gz")) %>% keep(file.exists)
      if (length(f)) f[1] else NA_character_ }),
    has_long = !is.na(long_reads),
    long_reads_ignored = has_long & (has_fwd | has_single),
    layout = case_when(has_fwd & has_rev ~ "PAIRED", has_single ~ "SINGLE", has_fwd ~ "SINGLE", has_long ~ "SINGLE", TRUE ~ NA_character_),
    file1 = case_when(has_fwd ~ raw_fwd, has_single ~ raw_single, has_long ~ long_reads, TRUE ~ NA_character_),
    file2 = if_else(layout == "PAIRED", raw_rev, NA_character_),
    accession_file = file.exists(file.path(reads_dir, "accession")),
    existing_sra = coalesce(`SRA accession`, if_else(accession_file, "reads/accession", NA_character_),
                            if_else(str_detect(imported_from %|% "", "SRA"), "imported_from SRA", NA_character_)),
    existing_biosample = coalesce(str_extract(`NCBI Biosample`, "^SAM[NDE][A-Z]?\\d+$"),
                                  str_extract(Biosample, "^SAM[NDE][A-Z]?\\d+$")),
    is_coassembly = str_starts(SampleID, "coassembly"),
    is_control = (is_blank_neg_control %|% "FALSE") %in% c("TRUE", "True", "1", "yes") |
      (is_mock_community_or_pos_control %|% "FALSE") %in% c("TRUE", "True", "1", "yes")
  ) %>%
  assign_env()

sel <- sel %>%
  mutate(status = case_when(
    !sample_type %in% types ~ "skip: sample type not selected",
    is_coassembly ~ "skip: coassembly (no raw reads of its own)",
    !dir_exists ~ "skip: no sample directory",
    !is.na(existing_sra) & !opt$include_submitted ~ "skip: already in SRA",
    is.na(layout) ~ "skip: raw reads not found",
    TRUE ~ "stage"))

# ---------------------------------------------------------------------------------------------------------------
# BioProject
# ---------------------------------------------------------------------------------------------------------------
bioproject_of <- datasets %>% select(StudyID = dataset, ds_bioproject = NCBI_BioProject)
sel <- sel %>%
  left_join(bioproject_of, by = "StudyID") %>%
  mutate(bioproject = opt$bioproject %||% NA_character_,
         bioproject = coalesce(bioproject, str_extract(ds_bioproject, "PRJ[A-Z]{1,2}\\d+"), str_extract(ProjectID, "^PRJ[A-Z]{1,2}\\d+$")))

# Previously registered BioSamples (second round, e.g. MAGs after the read submission)
if (!is.null(opt$biosample_accessions)) {
  acc <- read_tsv(opt$biosample_accessions, col_types = cols(.default = "c"), comment = "#")
  names(acc) <- str_remove(tolower(names(acc)), "^\\*")
  name_col <- intersect(c("sample_name", "biosampleid", "spuid", "sample name"), names(acc))[1]
  acc_col  <- intersect(c("accession", "biosample_accession", "biosample"), names(acc))[1]
  if (is.na(name_col) || is.na(acc_col)) stop("--biosample-accessions needs sample_name and accession columns")
  acc <- tibble(BioSampleID = acc[[name_col]], new_acc = acc[[acc_col]]) %>% filter(str_detect(new_acc, "^SAM"))
  sel <- sel %>% left_join(acc, by = "BioSampleID") %>%
    mutate(existing_biosample = coalesce(existing_biosample, new_acc)) %>% select(-new_acc)
  msg("Loaded {nrow(acc)} BioSample accessions from {opt$biosample_accessions}")
}

stage <- sel %>% filter(status == "stage")
msg("{nrow(stage)} samples to stage; {sum(sel$status != 'stage')} skipped (see samples_audit.tsv)")

# ---------------------------------------------------------------------------------------------------------------
# Instrument from FASTQ headers (sequencing_type is mostly empty in GLAMR metadata)
# ---------------------------------------------------------------------------------------------------------------
read_header <- function(fp) tryCatch({ con <- gzfile(fp, "r"); on.exit(close(con)); readLines(con, n = 1) }, error = function(e) NA_character_)
instrument_of <- function(header) {
  i <- which(map_lgl(instr_map$header_regex, ~ !is.na(header) && str_detect(header, .x)))
  if (length(i)) instr_map[i[1], ] else tibble(header_regex = NA, platform = "ILLUMINA", instrument_model = NA_character_, wgs_technology = "Illumina")
}
if (nrow(stage)) {
  headers <- parallel::mclapply(stage$file1, read_header, mc.cores = threads) %>% unlist()
  stage <- stage %>% mutate(fastq_header = headers) %>%
    bind_cols(map_dfr(headers, instrument_of) %>% select(platform, instrument_model, wgs_technology)) %>%
    mutate(instrument_model = if_else(!is.na(sequencing_type), sequencing_type, instrument_model))
} else {
  stage <- stage %>% mutate(fastq_header = character(), platform = character(), instrument_model = character(), wgs_technology = character())
}

# ---------------------------------------------------------------------------------------------------------------
# BioSample attribute tables
# ---------------------------------------------------------------------------------------------------------------
mandatory_of <- function(pkg) pkg_attrs %>% filter(package == pkg, use == "mandatory") %>% pull(attribute)
optional_of  <- function(pkg) pkg_attrs %>% filter(package == pkg, use != "mandatory") %>% pull(attribute)

package_for <- function(prefix, env) {
  p <- glue("{prefix}.{env}.6.0")
  ifelse(p %in% pkg_attrs$package, p, glue("{prefix}.miscellaneous.6.0"))
}

# Build long attribute table (one row per biosample x attribute) from GLAMR columns
biosample_attributes <- function(df) {
  base <- df %>%
    transmute(BioSampleID,
              collection_date = format_date(collection_date),
              geo_loc_name = coalesce(geo_map$ncbi_geo_loc_name[match(str_squish(geo_loc_name), geo_map$glamr_geo_loc_name)],
                                      if_else(is.na(geo_loc_name), NA_character_, paste0("USA: ", geo_loc_name))),
              lat_lon = format_lat_lon(lat, lon),
              env_broad_scale, env_local_scale, env_medium,
              host = if_else(host_associated & is.na(host), "Homo sapiens", host),
              neg_cont_type = if_else((is_blank_neg_control %|% "") %in% c("TRUE", "True"), "not provided", NA_character_),
              pos_cont_type = if_else((is_mock_community_or_pos_control %|% "") %in% c("TRUE", "True"), "mock community", NA_character_),
              glamr_sample_name = SampleName,
              glamr_biosample_id = BioSampleID,
              glamr_study_id = StudyID) %>%
    pivot_longer(-BioSampleID, names_to = "attribute", values_to = "value")

  fm <- field_map %>% filter(glamr_column %in% names(df), !attribute %in% c("host"))
  mapped <- df %>%
    select(BioSampleID, any_of(fm$glamr_column)) %>%
    mutate(across(-BioSampleID, as.character)) %>%
    pivot_longer(-BioSampleID, names_to = "glamr_column", values_to = "value") %>%
    inner_join(fm, by = "glamr_column") %>%
    mutate(value = with_unit(value, unit)) %>%
    select(BioSampleID, attribute, value)

  bind_rows(base, mapped) %>% filter(!is.na(value)) %>% distinct(BioSampleID, attribute, .keep_all = TRUE)
}

# One BioSample per GLAMR BioSampleID. Package prefix: MIMS if any shotgun runs, else MIMARKS.survey.
biosample_tbl <- stage %>%
  group_by(BioSampleID) %>%
  mutate(any_shotgun = any(sample_type %in% c("metagenome", "metatranscriptome")),
         glamr_sample_ids = paste(sort(unique(SampleID)), collapse = ",")) %>%
  slice(1) %>% ungroup() %>%
  mutate(package = package_for(if_else(any_shotgun, "MIMS.me", "MIMARKS.survey"), env_package),
         needs_registration = is.na(existing_biosample))

missing_value_for <- function(is_control) if_else(is_control, "missing: control sample", "not provided")

build_biosample_sheet <- function(bs, attrs, pkg) {
  mand <- mandatory_of(pkg)
  opt_attrs <- optional_of(pkg)
  wide <- attrs %>% filter(BioSampleID %in% bs$BioSampleID) %>%
    pivot_wider(names_from = attribute, values_from = value)
  for (m in mand) if (!m %in% names(wide)) wide[[m]] <- NA_character_
  wide <- bs %>% select(BioSampleID, organism, bioproject, is_control, sample_title) %>%
    left_join(wide, by = "BioSampleID")
  filled <- wide %>%
    mutate(across(all_of(mand), ~ if_else(is.na(.x), missing_value_for(is_control), .x)))
  missing_report <- wide %>%
    select(BioSampleID, all_of(mand)) %>%
    pivot_longer(-BioSampleID) %>% filter(is.na(value)) %>%
    group_by(BioSampleID) %>% summarise(missing_mandatory = paste(name, collapse = ";"))
  custom <- setdiff(names(filled), c("BioSampleID", "organism", "bioproject", "is_control", "sample_title", mand, opt_attrs, "description"))
  sheet <- filled %>%
    transmute(`*sample_name` = BioSampleID,
              sample_title,
              bioproject_accession = bioproject,
              `*organism` = organism,
              across(all_of(mand), .names = "*{.col}"),
              across(any_of(setdiff(opt_attrs, mand))),
              across(all_of(custom))) %>%
    select(where(~ !all(is.na(.x))) | starts_with("*") | any_of("bioproject_accession"))
  list(sheet = sheet, missing = missing_report)
}

write_ncbi_tsv <- function(df, fp) {
  dir.create(dirname(fp), recursive = TRUE, showWarnings = FALSE)
  write_tsv(df, fp, na = "")
}

# Remove previously generated sheets so re-runs don't leave stale packages behind
unlink(file.path(outdir, c("biosample", "mags/biosample")), recursive = TRUE)

attrs_long <- biosample_attributes(stage)
new_bs <- biosample_tbl %>%
  filter(needs_registration) %>%
  mutate(sample_title = str_squish(glue("{organism} {SampleName %|% ''} {geo_loc_name %|% ''} {format_date(collection_date) %|% ''}")))
attrs_long <- attrs_long %>%
  bind_rows(new_bs %>% transmute(BioSampleID, attribute = "glamr_sample_ids", value = glamr_sample_ids))

missing_all <- tibble(BioSampleID = character(), missing_mandatory = character())
bs_sheets <- list()
for (pkg in unique(new_bs$package)) {
  r <- build_biosample_sheet(new_bs %>% filter(package == pkg), attrs_long, pkg)
  write_ncbi_tsv(r$sheet, file.path(outdir, "biosample", glue("{pkg}.tsv")))
  bs_sheets[[pkg]] <- r$sheet
  missing_all <- bind_rows(missing_all, r$missing)
  msg("BioSample sheet {pkg}: {nrow(r$sheet)} samples")
}

# ---------------------------------------------------------------------------------------------------------------
# SRA metadata + read symlinks
# ---------------------------------------------------------------------------------------------------------------
link_file <- function(target, link) {
  target <- normalizePath(target, mustWork = TRUE)
  dir.create(dirname(link), recursive = TRUE, showWarnings = FALSE)
  rl <- Sys.readlink(link)
  if ((!is.na(rl) && nzchar(rl)) || file.exists(link)) {
    if (identical(rl, target)) return(invisible(link))
    file.remove(link)
  }
  file.symlink(target, link)
  invisible(link)
}

amp_desc <- function(target, f, r) {
  fseq <- primers$primer_sequence[match(f, primers$primer_name)]
  rseq <- primers$primer_sequence[match(r, primers$primer_name)]
  pr <- function(n, s) if_else(is.na(n), NA_character_, if_else(is.na(s), n, glue("{n} ({s})")))
  str_squish(glue("Amplicon sequencing of {target %|% 'marker gene'}",
                  "{if_else(is.na(f) & is.na(r), '', paste0(' using primers ', pr(f, fseq) %|% '?', ' and ', pr(r, rseq) %|% '?'))}."))
}

sra <- stage %>%
  mutate(
    library_strategy  = recode(sample_type, metagenome = "WGS", metatranscriptome = "RNA-Seq", amplicon = "AMPLICON"),
    library_source    = recode(sample_type, metagenome = "METAGENOMIC", metatranscriptome = "METATRANSCRIPTOMIC", amplicon = "METAGENOMIC"),
    library_selection = recode(sample_type, metagenome = "RANDOM", metatranscriptome = "cDNA", amplicon = "PCR"),
    design_description = case_when(
      sample_type == "metagenome" ~ "Shotgun metagenomic sequencing of community DNA.",
      sample_type == "metatranscriptome" ~ "Shotgun metatranscriptomic sequencing of community RNA (cDNA).",
      TRUE ~ amp_desc(amplicon_target, F_primer, R_primer)),
    filename  = if_else(layout == "PAIRED", glue("{SampleID}_R1.fastq.gz"), glue("{SampleID}.fastq.gz")),
    filename2 = if_else(layout == "PAIRED", glue("{SampleID}_R2.fastq.gz"), NA_character_),
    type_label = case_when(sample_type == "metagenome" ~ "Shotgun metagenome",
                           sample_type == "metatranscriptome" ~ "Metatranscriptome",
                           TRUE ~ str_squish(paste(amplicon_target %|% "", "amplicon"))),
    env_label = str_remove(organism, "\\s*metagenome$"),
    title = str_squish(glue("{type_label}{if_else(env_label == '', '', paste(' of', env_label))}: {SampleName %|% SampleID}")))

if (nrow(sra)) {
  pwalk(list(sra$file1, sra$filename), ~ link_file(..1, file.path(outdir, "sra/files", ..2)))
  sra %>% filter(!is.na(filename2)) %>% { pwalk(list(.$file2, .$filename2), ~ link_file(..1, file.path(outdir, "sra/files", ..2))) }
}

sra_sheet <- sra %>%
  transmute(biosample_accession = existing_biosample,
            sample_name = if_else(is.na(existing_biosample), BioSampleID, NA_character_),
            library_ID = SampleID, title, library_strategy, library_source, library_selection,
            library_layout = layout, platform, instrument_model, design_description,
            filetype = "fastq", filename, filename2, bioproject_accession = bioproject)
write_ncbi_tsv(sra_sheet, file.path(outdir, "sra/SRA_metadata.tsv"))
msg("SRA metadata: {nrow(sra_sheet)} runs; files symlinked in sra/files/")

# ---------------------------------------------------------------------------------------------------------------
# MAGs
# ---------------------------------------------------------------------------------------------------------------
read_if <- function(fp, ...) if (file.exists(fp)) suppressWarnings(suppressMessages(read_delim(fp, ..., col_types = cols(.default = "c"), progress = FALSE))) else NULL

mag_organism <- function(ncbi_tax, domain) {
  # lowest named rank of the GTDB->NCBI majority vote: species, else 'Genus sp.', else 'Taxon bacterium/archaeon'
  map2_chr(ncbi_tax, domain, function(tx, dom) {
    if (is.na(tx)) return(if_else(dom %|% "" == "Archaea", "uncultured archaeon", "uncultured bacterium"))
    ranks <- str_split_1(tx, ";") %>% str_remove("^[a-z]__") %>% str_trim()
    names(ranks) <- c("d", "p", "c", "o", "f", "g", "s")[seq_along(ranks)]
    suffix <- if_else(str_detect(tx, "Archaea"), "archaeon", "bacterium")
    if (!is.na(ranks["s"]) && ranks["s"] != "" && !str_detect(ranks["s"], " sp\\d")) return(ranks[["s"]])
    if (!is.na(ranks["g"]) && ranks["g"] != "") return(glue("{ranks[['g']]} sp."))
    named <- ranks[c("f", "o", "c", "p")] %>% discard(~ is.na(.x) || .x == "")
    if (length(named)) return(glue("{named[[1]]} {suffix}"))
    glue("uncultured {suffix}")
  })
}

assembler_version <- function(sample_dir) {
  log <- file.path(sample_dir, "assembly/megahit_noNORM/log")
  v <- if (file.exists(log)) str_extract(read_lines(log, n_max = 5), "MEGAHIT v[0-9.]+") %>% na.omit() %>% first() else NA
  str_remove(v %|% "MEGAHIT v1.2.9", "MEGAHIT v")
}

collect_mags <- function(s) {
  bdir <- file.path(s$sample_dir, "bins")
  fas <- Sys.glob(file.path(bdir, "drep/dereplicated_genomes/*.fa"))
  if (!length(fas)) return(NULL)
  info <- read_if(file.path(bdir, "drep/data_tables/genomeInfo.csv"), delim = ",") %||%
    read_if(file.path(bdir, "bins_for_drep/genome_info.csv"), delim = ",")
  if (is.null(info)) return(NULL)
  gtdb_dir <- c("GTDB_r232", "GTDB_release220", "GTDB") %>% file.path(bdir, .) %>% keep(dir.exists) %>% first()
  gtdb <- if (!is.null(gtdb_dir) && !is.na(gtdb_dir)) {
    bind_rows(read_if(file.path(gtdb_dir, "gtdbtk.bac120.summary.tsv"), delim = "\t"),
              read_if(file.path(gtdb_dir, "gtdbtk.ar53.summary.tsv"), delim = "\t")) %>%
      { if (nrow(.)) select(., genome_id = user_genome, gtdb_classification = classification) else NULL }
  }
  ncbi <- if (!is.null(gtdb_dir) && !is.na(gtdb_dir)) read_if(file.path(gtdb_dir, "gtdb_to_ncbi_taxonmy.tsv"), delim = "\t")
  cov <- read_if(file.path(bdir, "coverage_drep_bins.tsv"), delim = "\t")
  tibble(fasta = fas, genome = basename(fas), genome_id = str_remove(genome, "\\.fa$")) %>%
    left_join(info %>% { for (col in c("length", "N50")) if (!col %in% names(.)) .[[col]] <- NA_character_; . } %>%
                transmute(genome, completeness = as.numeric(completeness), contamination = as.numeric(contamination),
                          length = as.numeric(length), N50 = as.numeric(N50)), by = "genome") %>%
    { if (!is.null(gtdb)) left_join(., gtdb, by = "genome_id") else mutate(., gtdb_classification = NA_character_) } %>%
    { if (!is.null(ncbi)) left_join(., ncbi %>% select(genome_id = `Genome ID`, ncbi_majority = `Majority vote NCBI classification`), by = "genome_id")
      else mutate(., ncbi_majority = NA_character_) } %>%
    { if (!is.null(cov)) left_join(., cov %>% group_by(genome_id = Genome) %>% summarise(coverage = mean(as.numeric(Mean), na.rm = TRUE)), by = "genome_id")
      else mutate(., coverage = NA_real_) } %>%
    mutate(SampleID = s$SampleID, binner = str_match(genome_id, "_([A-Za-z0-9]+)_\\d+(_sub)?$")[, 2],
           megahit_version = assembler_version(s$sample_dir))
}

mags <- NULL
if (opt$mags) {
  # MAGs are taken from all selected metagenomes, including those whose reads are already in SRA
  mag_src <- sel %>% filter(sample_type == "metagenome", !is_coassembly, dir_exists, sample_type %in% types)
  mags_all <- mag_src %>% split(.$SampleID) %>% map_dfr(collect_mags)
  if (nrow(mags_all)) {
    mags <- mags_all %>%
      mutate(passes = completeness >= min_compl & contamination < max_contam) %>%
      left_join(mag_src %>% select(SampleID, BioSampleID, parent_biosample = existing_biosample, parent_organism = organism,
                                   parent_env_medium = env_medium, env_package, bioproject, sample_dir, StudyID), by = "SampleID")
    msg("MAGs: {sum(mags$passes, na.rm = TRUE)} of {nrow(mags)} dRep genomes pass >= {min_compl}% complete, < {max_contam}% contamination")
    mags <- mags %>% filter(passes)
  } else msg("MAGs: no dRep genomes found for selected samples")
}

binner_names <- c(metabat2 = "MetaBAT2", maxbin = "MaxBin2", maxbin2 = "MaxBin2", concoct = "CONCOCT", semibin = "SemiBin2",
                  vamb = "VAMB", metadecoder = "MetaDecoder")

if (!is.null(mags) && nrow(mags)) {
  # sample-level MIxS attributes for parent biosamples (also those already registered)
  parent_attrs <- biosample_attributes(sel %>% filter(SampleID %in% mags$SampleID) %>% distinct(BioSampleID, .keep_all = TRUE))
  mags <- mags %>%
    mutate(domain = str_extract(gtdb_classification, "(?<=d__)[A-Za-z]+"),
           organism = mag_organism(ncbi_majority, domain),
           binner_full = binner_names[tolower(binner)] %|% binner,
           parent_ref = parent_biosample %|% glue("{BioSampleID} (pending accession)"),
           package = package_for("MIMAG", env_package),
           mag_fasta_name = glue("{genome_id}.fa"))

  pwalk(list(mags$fasta, mags$mag_fasta_name), ~ link_file(..1, file.path(outdir, "mags/files", ..2)))

  mag_attrs <- mags %>%
    transmute(BioSampleID = genome_id,
              isolate = genome_id,
              isolation_source = str_remove(parent_env_medium, "\\s*\\[.*\\]$") %|% str_remove(parent_organism, " metagenome$"),
              derived_from = glue("This BioSample is a metagenome-assembled genome obtained from the {parent_organism} BioSample: {parent_ref}"),
              metagenome_source = parent_organism,
              compl_score = glue("{completeness}%"),
              contam_score = glue("{contamination}%"),
              compl_software = "CheckM v1 lineage_wf",
              assembly_software = glue("MEGAHIT v{megahit_version}"),
              binning_software = glue("{binner_full}; DAS Tool; dRep"),
              assembly_quality = if_else(completeness > 90 & contamination < 5, "High-quality draft genome", "Medium-quality draft genome"),
              gtdb_classification = glue("{gtdb_classification} (GTDB-Tk)"),
              glamr_sample_id = SampleID,
              parent = BioSampleID) %>%
    mutate(across(everything(), as.character)) %>%
    pivot_longer(-c(BioSampleID, parent), names_to = "attribute", values_to = "value") %>%
    bind_rows(
      # copy environmental attributes from the parent sample
      mags %>% select(BioSampleID = genome_id, parent = BioSampleID) %>%
        inner_join(parent_attrs %>% filter(!str_starts(attribute, "glamr_")) %>% rename(parent = BioSampleID),
                   by = "parent", relationship = "many-to-many")) %>%
    filter(!is.na(value)) %>% distinct(BioSampleID, attribute, .keep_all = TRUE) %>% select(-parent)

  mag_bs <- mags %>%
    transmute(BioSampleID = genome_id, organism, bioproject, is_control = FALSE, package,
              sample_title = glue("MAG {genome_id}: {organism}"))
  mag_sheets <- list()
  for (pkg in unique(mag_bs$package)) {
    r <- build_biosample_sheet(mag_bs %>% filter(package == pkg), mag_attrs, pkg)
    write_ncbi_tsv(r$sheet, file.path(outdir, "mags/biosample", glue("{pkg}.tsv")))
    mag_sheets[[pkg]] <- r$sheet
    missing_all <- bind_rows(missing_all, r$missing)
    msg("MAG BioSample sheet {pkg}: {nrow(r$sheet)} MAGs")
  }

  sel_instr <- if (nrow(stage)) stage %>% select(SampleID, wgs_technology) else tibble(SampleID = character(), wgs_technology = character())
  missing_tech <- setdiff(mags$SampleID, sel_instr$SampleID)
  if (length(missing_tech)) {
    fq <- sel %>% filter(SampleID %in% missing_tech) %>% transmute(SampleID, fp = coalesce(if_else(has_fwd, raw_fwd, NA), if_else(has_single, raw_single, NA)))
    h <- unlist(parallel::mclapply(fq$fp, read_header, mc.cores = threads))
    sel_instr <- bind_rows(sel_instr, tibble(SampleID = fq$SampleID, wgs_technology = map_dfr(h, instrument_of)$wgs_technology))
  }
  mags <- mags %>% left_join(sel_instr %>% distinct(SampleID, .keep_all = TRUE), by = "SampleID")

  genome_batch <- mags %>%
    transmute(biosample_sample_name = genome_id,
              biosample_accession = NA_character_,
              bioproject_accession = bioproject,
              organism,
              filename = mag_fasta_name,
              assembly_method = "MEGAHIT", assembly_method_version = glue("v{megahit_version}"),
              genome_coverage = if_else(is.na(coverage), NA_character_, glue("{round(coverage, 1)}x")),
              sequencing_technology = wgs_technology %|% "Illumina",
              genome_representation = "Full",
              completeness, contamination, length, N50,
              gtdb_classification, parent_biosample = parent_ref, glamr_sample_id = SampleID)
  write_ncbi_tsv(genome_batch, file.path(outdir, "mags/genome_batch.tsv"))
}

# ---------------------------------------------------------------------------------------------------------------
# md5 checksums (read through symlinks; nothing copied)
# ---------------------------------------------------------------------------------------------------------------
if (opt$md5) {
  files <- c(Sys.glob(file.path(outdir, "sra/files/*")), Sys.glob(file.path(outdir, "mags/files/*")))
  md5_fp <- file.path(outdir, "md5sums.tsv")
  done <- if (file.exists(md5_fp)) read_tsv(md5_fp, col_types = "cc") else tibble(file = character(), md5 = character())
  todo <- setdiff(basename(files), done$file)
  if (length(todo)) {
    msg("Computing md5 for {length(todo)} files with {threads} threads")
    paths <- files[basename(files) %in% todo]
    sums <- parallel::mclapply(paths, function(p) unname(tools::md5sum(p)), mc.cores = threads) %>% unlist()
    done <- bind_rows(done, tibble(file = basename(paths), md5 = sums))
  }
  write_tsv(done %>% filter(file %in% basename(files)), md5_fp)
}
md5_lookup <- if (file.exists(file.path(outdir, "md5sums.tsv"))) read_tsv(file.path(outdir, "md5sums.tsv"), col_types = "cc") else tibble(file = character(), md5 = character())

# ---------------------------------------------------------------------------------------------------------------
# Submission XML (UI-less submission; requires an NCBI submission group + SPUID namespace)
# ---------------------------------------------------------------------------------------------------------------
xml_description <- function(doc_root, comment) {
  d <- xml_add_child(doc_root, "Description")
  xml_add_child(d, "Comment", comment)
  org <- xml_add_child(d, "Organization", type = "institute", role = "owner")
  xml_add_child(org, "Name", env_get("NCBI_ORG_NAME", "University of Michigan"))
  email <- env_get("NCBI_CONTACT_EMAIL", "CONTACT_EMAIL_NOT_SET")
  ct <- xml_add_child(org, "Contact", email = email)
  nm <- xml_add_child(ct, "Name")
  xml_add_child(nm, "First", env_get("NCBI_CONTACT_FIRST", "FIRST_NOT_SET"))
  xml_add_child(nm, "Last", env_get("NCBI_CONTACT_LAST", "LAST_NOT_SET"))
  if (!is.null(opt$release_date)) xml_add_child(d, "Hold", release_date = opt$release_date)
}

spuid_ns <- env_get("NCBI_SPUID_NAMESPACE", "GLAMR")

add_spuid <- function(parent, id) xml_add_child(parent, "SPUID", id, spuid_namespace = spuid_ns)

add_biosample_action <- function(root, row, pkg) {
  # row: one-row tibble from a biosample sheet
  a <- xml_add_child(root, "Action")
  ad <- xml_add_child(a, "AddData", target_db = "BioSample")
  dt <- xml_add_child(ad, "Data", content_type = "XML")
  xc <- xml_add_child(dt, "XmlContent")
  bs <- xml_add_child(xc, "BioSample", schema_version = "2.0")
  add_spuid(xml_add_child(bs, "SampleId"), row$`*sample_name`)
  xml_add_child(xml_add_child(bs, "Descriptor"), "Title", row$sample_title %|% row$`*sample_name`)
  xml_add_child(xml_add_child(bs, "Organism"), "OrganismName", row$`*organism`)
  if (!is.na(row$bioproject_accession %||% NA)) xml_add_child(xml_add_child(bs, "BioProject"), "PrimaryId", row$bioproject_accession, db = "BioProject")
  xml_add_child(bs, "Package", pkg)
  at <- xml_add_child(bs, "Attributes")
  vals <- row %>% select(-any_of(c("*sample_name", "sample_title", "bioproject_accession", "*organism"))) %>%
    pivot_longer(everything(), values_transform = as.character) %>% filter(!is.na(value))
  for (i in seq_len(nrow(vals))) xml_add_child(at, "Attribute", vals$value[i], attribute_name = str_remove(vals$name[i], "^\\*"))
  add_spuid(xml_add_child(ad, "Identifier"), row$`*sample_name`)
}

add_ref <- function(parent, name, acc = NA, spuid = NA) {
  r <- xml_add_child(xml_add_child(parent, "AttributeRefId", name = name), "RefId")
  if (!is.na(acc)) xml_add_child(r, "PrimaryId", acc, db = name) else add_spuid(r, spuid)
}

add_file <- function(parent, fname, type) {
  m <- md5_lookup$md5[match(fname, md5_lookup$file)]
  f <- if (is.na(m)) xml_add_child(parent, "File", file_path = fname) else xml_add_child(parent, "File", file_path = fname, md5 = m)
  xml_add_child(f, "DataType", type)
}

if (opt$xml) {
  if (spuid_ns == "GLAMR" && is.na(env_get("NCBI_SPUID_NAMESPACE")))
    msg("NOTE: NCBI_SPUID_NAMESPACE not set; using placeholder 'GLAMR'. NCBI assigns the namespace with the submission group.")
  # reads: BioSamples + SRA runs
  if (nrow(sra)) {
    x <- xml_new_root("Submission")
    xml_description(x, glue("GLAMR {run_name}: {nrow(new_bs)} BioSamples, {nrow(sra)} SRA runs"))
    for (pkg in names(bs_sheets)) { sh <- bs_sheets[[pkg]]; for (i in seq_len(nrow(sh))) add_biosample_action(x, sh[i, ], pkg) }
    for (i in seq_len(nrow(sra))) {
      r <- sra[i, ]
      af <- xml_add_child(xml_add_child(x, "Action"), "AddFiles", target_db = "SRA")
      add_file(af, r$filename, "generic-data")
      if (!is.na(r$filename2)) add_file(af, r$filename2, "generic-data")
      attrs <- c(instrument_model = r$instrument_model %|% "unspecified", library_name = r$SampleID,
                 library_strategy = r$library_strategy, library_source = r$library_source,
                 library_selection = r$library_selection, library_layout = r$layout,
                 library_construction_protocol = r$design_description)
      iwalk(attrs, ~ xml_add_child(af, "Attribute", .x, name = .y))
      if (!is.na(r$bioproject)) add_ref(af, "BioProject", acc = r$bioproject)
      add_ref(af, "BioSample", acc = r$existing_biosample, spuid = r$BioSampleID)
      add_spuid(xml_add_child(af, "Identifier"), r$SampleID)
    }
    dir.create(file.path(outdir, "xml/reads"), recursive = TRUE, showWarnings = FALSE)
    write_xml(x, file.path(outdir, "xml/reads/submission.xml"))
    write_lines(c(sra$filename, na.omit(sra$filename2)) %>% file.path(outdir, "sra/files", .), file.path(outdir, "xml/reads/upload_files.txt"))
    msg("Wrote xml/reads/submission.xml")
  }
  # MAGs: MIMAG BioSamples + WGS genomes. Requires parent BioSample accessions.
  if (!is.null(mags) && nrow(mags)) {
    ready <- mags %>% filter(!is.na(parent_biosample))
    if (nrow(ready) < nrow(mags))
      msg("MAG XML: {nrow(mags) - nrow(ready)} MAGs skipped because their parent BioSample has no accession yet (re-run with --biosample-accessions)")
    if (nrow(ready)) {
      x <- xml_new_root("Submission")
      xml_description(x, glue("GLAMR {run_name}: {nrow(ready)} metagenome-assembled genomes"))
      for (pkg in unique(ready$package)) {
        sh <- mag_sheets[[pkg]] %>% filter(`*sample_name` %in% ready$genome_id)
        for (i in seq_len(nrow(sh))) add_biosample_action(x, sh[i, ], pkg)
      }
      for (i in seq_len(nrow(ready))) {
        r <- ready[i, ]
        af <- xml_add_child(xml_add_child(x, "Action"), "AddFiles", target_db = "WGS")
        add_file(af, r$mag_fasta_name, "wgs-contigs-fasta")
        g <- xml_add_child(xml_add_child(xml_add_child(af, "Meta", content_type = "XML"), "XmlContent"), "Genome")
        d <- xml_add_child(g, "Description")
        gm <- xml_add_child(xml_add_child(d, "GenomeAssemblyMetadataChoice"), "GenomeAssemblyMetadata")
        st <- xml_add_child(gm, "SequencingTechnologies", coverage = format(max(round(r$coverage %|% 1, 1), 0.1)))
        xml_add_child(st, "Technology", r$wgs_technology %|% "Illumina")
        xml_add_child(xml_add_child(gm, "Assembly"), "Method", "Other", other_description = "MEGAHIT", version = r$megahit_version)
        xml_add_child(gm, "AssemblyName", r$genome_id)
        xml_add_child(d, "GenomeRepresentation", "Full")
        xml_add_child(d, "ExpectedFinalVersion", "Yes")
        xml_add_child(d, "Notes", glue("Metagenome-assembled genome; CheckM completeness {r$completeness}%, contamination {r$contamination}%"))
        if (!is.na(r$bioproject)) add_ref(af, "BioProject", acc = r$bioproject)
        add_ref(af, "BioSample", spuid = r$genome_id)
        add_spuid(xml_add_child(af, "Identifier"), glue("{r$genome_id}_wgs"))
      }
      dir.create(file.path(outdir, "xml/mags"), recursive = TRUE, showWarnings = FALSE)
      write_xml(x, file.path(outdir, "xml/mags/submission.xml"))
      write_lines(file.path(outdir, "mags/files", ready$mag_fasta_name), file.path(outdir, "xml/mags/upload_files.txt"))
      msg("Wrote xml/mags/submission.xml")
    }
  }
}

# ---------------------------------------------------------------------------------------------------------------
# Audit table + README
# ---------------------------------------------------------------------------------------------------------------
audit <- sel %>%
  left_join(missing_all, by = "BioSampleID") %>%
  left_join(biosample_tbl %>% select(BioSampleID, package), by = "BioSampleID") %>%
  { if (nrow(stage)) left_join(., stage %>% select(SampleID, instrument_model, fastq_header), by = "SampleID") else mutate(., instrument_model = NA, fastq_header = NA) } %>%
  transmute(SampleID, BioSampleID, StudyID, sample_type, status,
            existing_sra, existing_biosample, bioproject, package, organism, env_rule_fallback,
            host_associated, is_control, layout, instrument_model, fastq_header, missing_mandatory, sample_dir,
            warnings = pmap_chr(list(status, host_associated, env_rule_fallback, is.na(bioproject), missing_mandatory, is.na(instrument_model), long_reads_ignored),
                                function(st, host, fb, nobp, miss, noinst, lri) {
                                  if (st != "stage") return(NA_character_)
                                  w <- c(if (isTRUE(host)) "host-associated: raw reads may contain human sequences (host depletion TODO)",
                                         if (isTRUE(fb)) "no organism_map rule matched env_medium; generic 'metagenome' used",
                                         if (nobp) "no BioProject accession",
                                         if (!is.na(miss)) paste("missing mandatory:", miss),
                                         if (noinst) "instrument_model not detected from FASTQ header",
                                         if (isTRUE(lri)) "long reads also present but not staged (short reads used)")
                                  if (length(w)) paste(w, collapse = " | ") else NA_character_
                                }))
write_ncbi_tsv(audit, file.path(outdir, "samples_audit.tsv"))
if (!is.null(mags)) write_ncbi_tsv(mags %>% select(-fasta), file.path(outdir, "mags/mags_audit.tsv"))

n_host <- sum(stage$host_associated)
readme <- c(
  glue("# NCBI submission staging: {run_name}"), "",
  glue("Generated {Sys.time()} by `code/ncbi_submission/stage_ncbi_submission.R`."), "",
  "## Contents", "",
  glue("- Samples considered: {nrow(sel)}; staged: {nrow(stage)} (see `samples_audit.tsv` for skipped samples and warnings)"),
  glue("- New BioSamples to register: {nrow(new_bs)} in `biosample/` ({paste(names(bs_sheets), collapse = ', ')})"),
  glue("- SRA runs: {nrow(sra)} in `sra/SRA_metadata.tsv`; read files symlinked in `sra/files/`"),
  if (!is.null(mags)) glue("- MAGs: {nrow(mags)} in `mags/` (MIMAG BioSample sheets, `genome_batch.tsv`, FASTAs symlinked in `mags/files/`)"),
  if (opt$xml) "- `xml/reads/submission.xml` and `xml/mags/submission.xml` for UI-less submission", "",
  "## Warnings", "",
  if (n_host > 0) glue("- **{n_host} host-associated (e.g. human gut) samples are staged with RAW reads.** These must be host-depleted before public release. TODO: add a host-depletion step for gut microbiome uploads (outside core GLAMR scope)."),
  if (any(is.na(stage$bioproject))) "- Some samples have no BioProject accession. Create one in the Submission Portal (or pass `--bioproject`) and fill `bioproject_accession`.",
  if (nrow(missing_all)) glue("- {nrow(missing_all)} BioSamples (including MAG BioSamples) are missing mandatory MIxS fields; filled with 'not provided'. See `missing_mandatory` in `samples_audit.tsv`."),
  "- Check `geo_loc_name` values (from `config/ncbi_submission/geo_loc_map.tsv`); Great Lakes samples default to USA.",
  "", "## Next steps (Submission Portal, web)", "",
  "1. Upload files to your NCBI preload folder: `code/ncbi_submission/ncbi_upload.sh <this dir> --mode preload`",
  "2. https://submit.ncbi.nlm.nih.gov/subs/biosample/ : batch upload each `biosample/*.tsv` (one submission per package).",
  "3. https://submit.ncbi.nlm.nih.gov/subs/sra/ : upload `sra/SRA_metadata.tsv` and choose the preload folder. If BioSamples were registered in step 2, replace `sample_name` with `biosample_accession` (or submit BioSample+SRA together and the portal links by sample_name).",
  "4. MAGs, after read BioSamples have accessions: re-run this script with `--biosample-accessions <NCBI attributes report>` to fill `derived_from`, then register `mags/biosample/*.tsv` and submit genomes via https://submit.ncbi.nlm.nih.gov/subs/genome/ (batch, using `mags/genome_batch.tsv`).",
  "", "## Next steps (UI-less XML)", "",
  "1. `code/ncbi_submission/ncbi_upload.sh <this dir> --mode xml --set reads --target test` then inspect `xml/reads/reports/`.",
  "2. When the Test submission is clean, repeat with `--target production`.",
  "3. Re-run staging with `--biosample-accessions` (from the reads report) and `--xml`, then submit `--set mags`."
)
write_lines(readme, file.path(outdir, "README.md"))

msg("Done. See {file.path(outdir, 'README.md')}")
