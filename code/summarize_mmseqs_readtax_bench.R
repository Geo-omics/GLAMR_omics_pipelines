#!/usr/bin/env Rscript
# Summarise the MMseqs2 read-taxonomy parameter sweep produced by
# code/benchmark_mmseqs_readtax.sh
#
# For each config reports speed and sensitivity, plus agreement against the
# 'baseline' config so you can see what lowering sensitivity actually costs.
#
# Usage: code/summarize_mmseqs_readtax_bench.R <outdir>

suppressPackageStartupMessages({
  library(tidyverse)
})

args <- commandArgs(trailingOnly = TRUE)
outdir <- if (length(args) >= 1) args[1] else stop("usage: summarize_mmseqs_readtax_bench.R <outdir>")

lca_cols <- c("read", "taxid", "rank", "name", "n_frag", "n_assigned", "n_agree", "support", "lineage")
aln_cols <- c("query", "target", "pident", "alnlen", "mismatch", "gapopen",
              "qstart", "qend", "tstart", "tend", "evalue", "bits")

timings <- read_tsv(file.path(outdir, "timings.tsv"), show_col_types = FALSE)

read_lca <- function(name) {
  f <- file.path(outdir, "results", paste0(name, "_lca.tsv"))
  if (!file.exists(f)) return(NULL)
  read_tsv(f, col_names = lca_cols, show_col_types = FALSE,
           col_types = cols(.default = col_character())) %>%
    mutate(config = name)
}

read_aln <- function(name) {
  f <- file.path(outdir, "results", paste0(name, "_tophit_aln"))
  if (!file.exists(f)) return(NULL)
  read_tsv(f, col_names = aln_cols, show_col_types = FALSE) %>%
    mutate(config = name)
}

configs <- timings$config
lca <- map(configs, read_lca) %>% compact() %>% bind_rows()
aln <- map(configs, read_aln) %>% compact() %>% bind_rows()

if (nrow(lca) == 0) stop("no *_lca.tsv results found in ", file.path(outdir, "results"))

# Pull a named rank out of the taxonkit-style lineage string (e.g. "g_Microcystis")
rank_from_lineage <- function(lineage, prefix) {
  m <- str_extract(lineage, paste0("(?<=", prefix, "_)[^;]+"))
  replace_na(m, NA_character_)
}

lca_annot <- lca %>%
  mutate(
    classified = !rank %in% c("no rank", "unclassified") & taxid != "0",
    genus   = rank_from_lineage(lineage, "g"),
    phylum  = rank_from_lineage(lineage, "p"),
    species = rank_from_lineage(lineage, "s")
  )

n_reads <- lca_annot %>% count(config, name = "n_reads_in_output")

per_config <- lca_annot %>%
  group_by(config) %>%
  summarise(
    n_reads          = n(),
    frac_classified  = mean(classified),
    frac_genus       = mean(!is.na(genus)),
    frac_species     = mean(!is.na(species)),
    .groups = "drop"
  )

aln_stats <- aln %>%
  group_by(config) %>%
  summarise(
    n_tophits     = n(),
    mean_pident   = mean(pident, na.rm = TRUE),
    median_pident = median(pident, na.rm = TRUE),
    frac_below_35 = mean(pident < 0.35, na.rm = TRUE),
    .groups = "drop"
  )

# ---- agreement with baseline ----
baseline_name <- if ("baseline" %in% configs) "baseline" else configs[1]
message("Using '", baseline_name, "' as the agreement reference")

base_tbl <- lca_annot %>%
  filter(config == baseline_name) %>%
  select(read, base_genus = genus, base_phylum = phylum, base_classified = classified)

agreement <- lca_annot %>%
  filter(config != baseline_name) %>%
  inner_join(base_tbl, by = "read") %>%
  group_by(config) %>%
  summarise(
    # of reads the baseline classified to genus, how many does this config also
    # place in the SAME genus (recall), and how often does it disagree (error)
    genus_recall     = sum(!is.na(genus) & genus == base_genus, na.rm = TRUE) /
                       sum(!is.na(base_genus)),
    genus_conflict   = sum(!is.na(genus) & !is.na(base_genus) & genus != base_genus) /
                       sum(!is.na(genus) & !is.na(base_genus)),
    phylum_recall    = sum(!is.na(phylum) & phylum == base_phylum, na.rm = TRUE) /
                       sum(!is.na(base_phylum)),
    phylum_conflict  = sum(!is.na(phylum) & !is.na(base_phylum) & phylum != base_phylum) /
                       sum(!is.na(phylum) & !is.na(base_phylum)),
    .groups = "drop"
  )

summary_tbl <- timings %>%
  left_join(per_config, by = "config") %>%
  left_join(aln_stats, by = "config") %>%
  left_join(agreement, by = "config") %>%
  mutate(
    wall_min   = round(wall_s / 60, 1),
    speedup    = round(wall_s[config == baseline_name] / wall_s, 2),
    max_rss_gb = round(max_rss_kb / 1024 / 1024, 1)
  ) %>%
  select(config, wall_min, speedup, max_rss_gb,
         frac_classified, frac_genus, frac_species,
         mean_pident, frac_below_35,
         genus_recall, genus_conflict, phylum_recall, phylum_conflict,
         flags) %>%
  arrange(desc(speedup))

out_tsv <- file.path(outdir, "summary.tsv")
write_tsv(summary_tbl, out_tsv)

options(width = 250)
print(as.data.frame(summary_tbl %>% select(-flags)), row.names = FALSE, digits = 3)
message("\nFull table (with flags) written to: ", out_tsv)

# ---- community-composition comparison: does relative abundance shift? ----
if (nrow(lca_annot %>% filter(!is.na(phylum))) > 0) {
  comp <- lca_annot %>%
    filter(!is.na(phylum)) %>%
    count(config, phylum) %>%
    group_by(config) %>%
    mutate(rel_abund = n / sum(n)) %>%
    ungroup() %>%
    select(-n) %>%
    pivot_wider(names_from = config, values_from = rel_abund, values_fill = 0) %>%
    arrange(desc(.data[[baseline_name]]))

  write_tsv(comp, file.path(outdir, "phylum_composition.tsv"))
  message("Phylum composition comparison written to: ",
          file.path(outdir, "phylum_composition.tsv"))
  print(as.data.frame(head(comp, 15)), row.names = FALSE, digits = 3)
}
