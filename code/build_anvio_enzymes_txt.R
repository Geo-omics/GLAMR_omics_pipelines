#!/usr/bin/env Rscript

'Build anvi\'o "enzymes-txt" inputs for anvi-estimate-metabolism (KEGG module
completeness) from GLAMR KO annotations + bbmap gene coverage.

anvi-estimate-metabolism --enzymes-txt treats every row of a file as coming from
one genome, so:
  community  one file per sample. Genes are summed per KO first, so a KO\'s
             coverage is the community depth of that function and anvi\'o\'s
             module avg_coverage is the mean over the KOs it found.
  bins       one file per genome bin (--contig_bins), one row per gene.

Coverage is bbmap\'s mean fold coverage per gene. bbmap does not report breadth,
so detection is written as 1 for genes with any mapped reads (0 otherwise).

Usage:
  build_anvio_enzymes_txt.R --annot=<f> --format=<fmt> --rpkm=<f> --out=<f> [--contig_bins=<f> --bin_info=<f> --bin_dir=<d> --genomes=<d>]
  build_anvio_enzymes_txt.R (-h | --help)

Options:
  --annot=<f>        KOfamScan results (detail or detail-tsv) or eggNOG *.emapper.annotations.
  --format=<fmt>     Annotation format: "kofam" or "eggnog".
  --rpkm=<f>         bbmap *_READSvsGENES.rpkm from rule calc_gene_abundance.
  --out=<f>          Community enzymes-txt.
  --contig_bins=<f>  Optional contig_bins.rds from rule standardize_bins; also write per-bin files.
  --bin_info=<f>     {sample}_bins.tsv written alongside contig_bins.rds, used to drop non-genome bins.
  --bin_dir=<d>      Directory for per-bin enzymes-txt files ({bin}.txt).
  --genomes=<d>      Directory of genome FASTAs (e.g. bins/drep/dereplicated_genomes); restricts
                     the per-bin files to those bins. Without it, every raw bin is written.
' -> doc

suppressPackageStartupMessages({
  library(docopt)
  library(tidyverse)
})

opt <- docopt(doc)
stopifnot(opt$format %in% c("kofam", "eggnog"))

# --- gene coverage -----------------------------------------------------------
# no comment="#": prodigal gene headers contain " # " (see build_humann_genetable.R)
rpkm_lines <- read_lines(opt$rpkm)
cov <- rpkm_lines[!str_starts(rpkm_lines, "#")] %>%
  str_split_fixed("\t", 8) %>%
  as_tibble(.name_repair = "minimal") %>%
  set_names(c("name", "length", "bases", "coverage", "reads", "rpkm", "frags", "fpkm")) %>%
  transmute(gene_id = str_split_i(name, " # ", 1), coverage = as.numeric(coverage), reads = as.numeric(reads))

# --- gene -> KO ------------------------------------------------------------------
gene_ko <- switch(opt$format,
  kofam = read_lines(opt$annot) %>%
    str_subset("^\\s*\\*") %>%
    str_trim() %>%
    str_split_fixed("\\s+", 4) %>%
    as_tibble(.name_repair = "minimal") %>%
    set_names(c("star", "gene_id", "ko", "rest")) %>%
    distinct(gene_id, ko),
  # emapper-3 writes bare K numbers, emapper-2 "ko:K00001"
  eggnog = read_tsv(opt$annot, comment = "##", col_types = cols(.default = col_character()),
                    quote = "", na = character()) %>%
    select(gene_id = `#query`, ko = KEGG_ko) %>%
    filter(ko != "-") %>%
    separate_longer_delim(ko, ",") %>%
    mutate(ko = str_remove(ko, "^ko:")) %>%
    distinct(gene_id, ko)
)
message("genes with a KO: ", n_distinct(gene_ko$gene_id), " (", n_distinct(gene_ko$ko), " KOs)")

hits <- gene_ko %>% inner_join(cov, by = "gene_id")

write_enzymes <- function(x, f) {
  x %>%
    transmute(gene_id, enzyme_accession = ko, source = "KOfam",
              coverage = round(coverage, 4), detection = as.integer(reads > 0)) %>%
    write_tsv(f)
}

# --- community: one row per KO -------------------------------------------------
hits %>%
  group_by(ko) %>%
  summarise(coverage = sum(coverage), reads = sum(reads), .groups = "drop") %>%
  mutate(gene_id = str_c(ko, "_community")) %>%
  write_enzymes(opt$out)

# --- bins: one file per genome bin -----------------------------------------
if (!is.null(opt$contig_bins)) {
  # metabat2's catch-all bins are not genomes
  non_genome_bins <- read_tsv(opt$bin_info, show_col_types = FALSE) %>%
    filter(str_detect(orig_bin_name, "\\.(tooShort|lowDepth|unbinned)$")) %>%
    pull(new_bin_name)

  contig_bins <- read_rds(opt$contig_bins) %>%
    transmute(contig, bin = as.character(new_bin_name)) %>%
    filter(contig != "bad bin", !bin %in% non_genome_bins) %>%
    distinct()

  # Optional restriction to a genome set; dRep names genomes "{new_bin_name}.fa"
  if (!is.null(opt$genomes)) {
    keep <- list.files(opt$genomes, pattern = "\\.(fa|fna|fasta)$") %>%
      str_remove("\\.(fa|fna|fasta)$")
    stopifnot("no genome FASTAs found in --genomes" = length(keep) > 0)
    contig_bins <- contig_bins %>% filter(bin %in% keep)
  }

  dir.create(opt$bin_dir, recursive = TRUE, showWarnings = FALSE)
  per_bin <- hits %>%
    mutate(contig = str_remove(gene_id, "_[0-9]+$")) %>%
    inner_join(contig_bins, by = "contig", relationship = "many-to-many") %>%
    group_by(bin)
  group_walk(per_bin, \(x, k) write_enzymes(x, file.path(opt$bin_dir, str_c(k$bin, ".txt"))))
  message("bin files written: ", n_groups(per_bin))
}
