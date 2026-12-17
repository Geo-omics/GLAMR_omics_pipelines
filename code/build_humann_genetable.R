#!/usr/bin/env Rscript

'Build a HUMAnN3 "genetable" input from GLAMR gene annotations + bbmap gene abundances.

The resulting table is fed to HUMAnN3 with --input-format genetable, which skips
all read mapping and runs only the pathway quantification step (MinPath +
structured MetaCyc abundance/coverage). Abundances are RPK (reads per kilobase),
matching the units HUMAnN itself emits in *_genefamilies.tsv.

Annotations can come from KOfamScan or eggNOG-mapper:
  kofam   significant KO hits; EC space is reached through --ko2ec
  eggnog  the EC column of *.emapper.annotations is used directly for EC space,
          KEGG_ko for KO space

Usage:
  build_humann_genetable.R --annot=<f> --format=<fmt> --rpkm=<f> --out=<f> [--ko2ec=<f>] [--space=<s>] [--contig_bins=<f> --bin_info=<f> --genomes=<d>] [--sample=<s>]
  build_humann_genetable.R (-h | --help)

Options:
  --annot=<f>        Annotation file: KOfamScan results (detail or detail-tsv) or eggNOG *.emapper.annotations.
  --format=<fmt>     Annotation format: "kofam" or "eggnog".
  --rpkm=<f>         bbmap *_READSvsGENES.rpkm from rule calc_gene_abundance.
  --out=<f>          Output gene table (tsv).
  --ko2ec=<f>        KO -> level-4 EC map [default: data/reference/humann_metacyc_ec/ko_to_ec.tsv].
  --space=<s>        Feature space for the gene table: "ec" or "ko" [default: ec].
  --contig_bins=<f>  Optional contig_bins.rds from rule standardize_bins; emits a bin-stratified table.
  --bin_info=<f>     {sample}_bins.tsv written alongside contig_bins.rds, used to drop non-genome bins.
  --genomes=<d>      Directory of genome FASTAs (e.g. bins/drep/dereplicated_genomes); restricts
                     stratification to those bins. Without it, every raw bin from every binner is used.
  --sample=<s>       Sample name used in the column header [default: sample].
' -> doc

suppressPackageStartupMessages({
  library(docopt)
  library(tidyverse)
})

opt <- docopt(doc)

stopifnot(opt$format %in% c("kofam", "eggnog"), opt$space %in% c("ec", "ko"))

# --- gene abundances -> RPK -------------------------------------------------
# bbmap writes the full prodigal header in #Name; the gene id is the first token.
# NB: do not use comment="#" -- prodigal gene headers contain " # " themselves,
# which would truncate every data row mid-line.
rpkm_lines <- read_lines(opt$rpkm)
rpkm <- rpkm_lines[!str_starts(rpkm_lines, "#")] %>%
  str_split_fixed("\t", 8) %>%
  as_tibble(.name_repair = "minimal") %>%
  set_names(c("name", "length", "bases", "coverage", "reads", "rpkm", "frags", "fpkm")) %>%
  transmute(
    gene_id = str_split_i(name, " # ", 1),
    length  = as.numeric(length),
    reads   = as.numeric(reads)
  ) %>%
  filter(length > 0) %>%
  mutate(rpk = reads / (length / 1000))

# total reads, for the UNMAPPED row
total_reads <- rpkm_lines %>%
  str_subset("^#Reads") %>%
  str_extract("[0-9]+") %>%
  as.numeric()

# --- gene -> feature (KO or level-4 EC) -------------------------------------
read_kofam <- function(f) {
  # Both the aligned "detail" and "detail-tsv" formats are whitespace-splittable;
  # significant hits are flagged with "*" in the first field.
  gene_ko <- read_lines(f) %>%
    str_subset("^\\s*\\*") %>%
    str_trim() %>%
    str_split_fixed("\\s+", 4) %>%
    as_tibble(.name_repair = "minimal") %>%
    set_names(c("star", "gene_id", "ko", "rest")) %>%
    distinct(gene_id, ko)

  message("significant KO hits: ", nrow(gene_ko))

  if (opt$space == "ko") return(gene_ko %>% rename(feature = ko))

  ko2ec <- read_tsv(opt$ko2ec, col_names = c("ko", "feature"), show_col_types = FALSE)
  gene_ko %>%
    inner_join(ko2ec, by = "ko", relationship = "many-to-many") %>%
    distinct(gene_id, feature)
}

read_eggnog <- function(f) {
  # emapper-3 writes "ec:1.2.3.4" and bare K numbers; emapper-2 writes bare ECs
  # and "ko:K00001". Both are comma-separated lists, "-" when absent.
  col <- if (opt$space == "ec") "EC" else "KEGG_ko"

  read_tsv(f, comment = "##", col_types = cols(.default = col_character()),
           quote = "", na = character()) %>%
    rename(gene_id = `#query`) %>%
    select(gene_id, feature = all_of(col)) %>%
    filter(feature != "-") %>%
    separate_longer_delim(feature, ",") %>%
    mutate(feature = str_remove(feature, "^(ec|ko):")) %>%
    # HUMAnN's MetaCyc reactions only use complete (level-4) ECs
    filter(opt$space == "ko" | str_detect(feature, "^[0-9]+\\.[0-9]+\\.[0-9]+\\.[0-9]+$")) %>%
    distinct(gene_id, feature)
}

gene_feat <- switch(opt$format, kofam = read_kofam, eggnog = read_eggnog)(opt$annot)

message("annotated genes (", opt$space, "): ", n_distinct(gene_feat$gene_id))

# A gene with several features contributes its full abundance to each, as
# HUMAnN does for multi-EC reactions.
feat_tbl <- gene_feat %>% inner_join(rpkm, by = "gene_id")

# --- optional bin stratification --------------------------------------------
# HUMAnN reads "feature|bug" as a stratified row and runs MinPath once per bug.
# contig_bins.rds holds every raw bin from every binner, so a contig can sit in
# one bin per binner: bin-level rows are each correct on their own but are not
# expected to sum to the community row.
if (!is.null(opt$contig_bins)) {
  # metabat2's catch-all bins are not genomes
  non_genome_bins <- read_tsv(opt$bin_info, show_col_types = FALSE) %>%
    filter(str_detect(orig_bin_name, "\\.(tooShort|lowDepth|unbinned)$")) %>%
    pull(new_bin_name)

  contig_bins <- read_rds(opt$contig_bins) %>%
    transmute(contig, bin = as.character(new_bin_name)) %>%
    filter(contig != "bad bin", !bin %in% non_genome_bins) %>%
    distinct()

  # Optional restriction to a genome set. dRep names each dereplicated genome
  # "{new_bin_name}.fa", so the file names join straight onto contig_bins.
  if (!is.null(opt$genomes)) {
    keep <- list.files(opt$genomes, pattern = "\\.(fa|fna|fasta)$") %>%
      str_remove("\\.(fa|fna|fasta)$")
    stopifnot("no genome FASTAs found in --genomes" = length(keep) > 0)
    missing <- setdiff(keep, contig_bins$bin)
    if (length(missing)) warning("genomes absent from contig_bins: ", length(missing))
    contig_bins <- contig_bins %>% filter(bin %in% keep)
  }

  message("bins used for stratification: ", n_distinct(contig_bins$bin),
          " (dropped non-genome bins: ", str_c(non_genome_bins, collapse = ", "), ")")

  strat <- feat_tbl %>%
    mutate(contig = str_remove(gene_id, "_[0-9]+$")) %>%
    inner_join(contig_bins, by = "contig", relationship = "many-to-many") %>%
    group_by(feature = str_c(feature, "|", bin)) %>%
    summarise(rpk = sum(rpk), .groups = "drop") %>%
    arrange(feature)
} else {
  strat <- NULL
}

community <- feat_tbl %>%
  group_by(feature) %>%
  summarise(rpk = sum(rpk), .groups = "drop")

annotated_reads <- feat_tbl %>% distinct(gene_id, reads) %>% pull(reads) %>% sum()
unmapped <- max(total_reads - annotated_reads, 0)

out <- bind_rows(
  tibble(feature = "UNMAPPED", rpk = unmapped),
  community %>% arrange(desc(rpk)),
  strat
)

# HUMAnN ignores the header for parsing but the column name carries the sample id
write_lines(str_c("# Gene Family\t", opt$sample, "_Abundance-RPKs"), opt$out)
write_tsv(out, opt$out, col_names = FALSE, append = TRUE)

message("wrote ", nrow(out), " rows to ", opt$out)
