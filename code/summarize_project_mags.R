#!/usr/bin/env Rscript

'Summarize project-level dereplicated MAGs and their abundance (rule project_mag_summary).

Usage:
  summarize_project_mags.R --project=NAME --selected=FILE --drep_dir=DIR --coverm=FILE --out_mags=FILE --out_abund=FILE

Options:
  --project=NAME      Project name, added as a column
  --selected=FILE     selected_bins.tsv from select_project_mags.R
  --drep_dir=DIR      dRep work directory (data_tables/Cdb.csv and Wdb.csv)
  --coverm=FILE       coverm genome sparse output for all project samples
  --out_mags=FILE     Output table of representative MAGs
  --out_abund=FILE    Output long table of MAG abundance per sample
  -h --help           Show this help screen.
' -> doc

library(docopt)
arguments <- docopt(doc)

suppressPackageStartupMessages(library(tidyverse))

selected <- read_tsv(arguments$selected, show_col_types = FALSE, col_types = cols(bin = "c", sample = "c"))

cdb_file <- file.path(arguments$drep_dir, "data_tables/Cdb.csv")
wdb_file <- file.path(arguments$drep_dir, "data_tables/Wdb.csv")

if (file.exists(cdb_file) && file.exists(wdb_file)) {
  cdb <- read_csv(cdb_file, show_col_types = FALSE) |>
    transmute(bin = str_remove(genome, "\\.fa$"), primary_cluster, secondary_cluster)
  wdb <- read_csv(wdb_file, show_col_types = FALSE) |>
    transmute(genome = str_remove(genome, "\\.fa$"), secondary_cluster = cluster, drep_score = score)

  members <- cdb |>
    left_join(selected |> select(bin, selection), by = "bin") |>
    group_by(secondary_cluster) |>
    summarise(n_members = n(),
              n_samples = n_distinct(str_remove(bin, "_[^_]+_\\d+$")),
              n_rescued_members = sum(selection == "rescued", na.rm = TRUE),
              members = paste(bin, collapse = ","),
              .groups = "drop")

  mags <- wdb |>
    left_join(members, by = "secondary_cluster") |>
    left_join(selected |>
                select(genome = bin, sample, Completeness, Contamination, strain_heterogeneity,
                       other_contam, selection, classification),
              by = "genome") |>
    mutate(project = arguments$project, .before = 1) |>
    arrange(secondary_cluster)
} else {
  message("No dRep output (no qualifying bins), writing empty tables")
  mags <- tibble(project = character(), genome = character(), secondary_cluster = character())
}

write_tsv(mags, arguments$out_mags)

# coverm names each sample after its first read file ({sample}_fwd.fastq.gz), possibly
# prefixed with the reference path
abund <- read_tsv(arguments$coverm, show_col_types = FALSE, col_types = cols(Sample = "c", Genome = "c"))

abund <- abund |>
  mutate(project = arguments$project,
         sample = Sample |> basename() |> str_remove("_fwd\\.fastq\\.gz$") |> str_remove("\\.fastq\\.gz$")) |>
  select(project, sample, genome = Genome, everything(), -Sample)

write_tsv(abund, arguments$out_abund)

message(nrow(mags), " representative MAGs; abundance for ", n_distinct(abund$sample), " samples")
