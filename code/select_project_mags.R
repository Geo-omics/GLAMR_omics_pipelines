#!/usr/bin/env Rscript

'Select bins from all samples of a project for project-level dereplication (rule project_mag_select).

Bins pass the main filter on CheckM1 completeness, contamination, and contamination not
explained by strain heterogeneity. A taxon (GTDB classification truncated at --rescue_rank,
empty ranks kept so that novel lineages are their own taxon) with no bin passing the main
filter keeps its single best bin (dRep-style score) if that bin clears the rescue floor.

Usage:
  select_project_mags.R --project_dir=DIR --samples=LIST --out_dir=DIR --link_dir=DIR [options]

Options:
  --project_dir=DIR                 Project directory, e.g. data/projects/set_122
  --samples=LIST                    Comma-separated samples whose bins are considered
  --out_dir=DIR                     Directory for the selection tables and QC plots
  --link_dir=DIR                    Directory the selected bins are linked into for dRep
  --min_completeness=NUM            Main filter: completeness greater than [default: 75]
  --max_contamination=NUM           Main filter: contamination less than [default: 25]
  --max_other_contam=NUM            Main filter: non-strain contamination less than [default: 5]
  --rescue_min_completeness=NUM     Rescue floor: completeness greater than [default: 30]
  --rescue_max_contamination=NUM    Rescue floor: contamination less than [default: 25]
  --rescue_rank=RANK                Rank that defines a taxon for rescue [default: species]
  --drep_pa=NUM                     dRep primary ANI (only recorded) [default: 0.9]
  --drep_sa=NUM                     dRep secondary ANI (only recorded) [default: 0.99]
  -h --help                         Show this help screen.
' -> doc

library(docopt)
arguments <- docopt(doc)

# # for testing interactively
# arguments <- docopt(doc, args = c("--project_dir=data/projects/GVHDset2", "--samples=GVHDsamp_1,GVHDsamp_2",
#                                   "--out_dir=tmp/project_mags_test/selection", "--link_dir=tmp/project_mags_test/drep_input"))

suppressPackageStartupMessages(library(tidyverse))

num <- function(x) as.numeric(arguments[[x]])
thr <- list(min_completeness = num("min_completeness"),
            max_contamination = num("max_contamination"),
            max_other_contam = num("max_other_contam"),
            rescue_min_completeness = num("rescue_min_completeness"),
            rescue_max_contamination = num("rescue_max_contamination"),
            rescue_rank = arguments$rescue_rank,
            drep_pa = num("drep_pa"),
            drep_sa = num("drep_sa"))

ranks <- c("domain", "phylum", "class", "order", "family", "genus", "species")
if (!thr$rescue_rank %in% ranks) stop("--rescue_rank must be one of: ", paste(ranks, collapse = ", "))
rank_n <- match(thr$rescue_rank, ranks)

samples <- str_split_1(arguments$samples, ",") |> discard(~ .x == "")
sample_dirs <- file.path(arguments$project_dir, "metagenomes", samples)

dir.create(arguments$out_dir, recursive = TRUE, showWarnings = FALSE)

####
# Read CheckM1 (all raw bins) and GTDB-Tk r232 (bins_for_drep) results for every sample

read_checkm <- function(sample, sample_dir) {
  read_tsv(file.path(sample_dir, "bins/all_raw_bins/checkm.txt"), show_col_types = FALSE,
           col_types = cols(`Bin Id` = "c", .default = "?")) |>
    transmute(bin = `Bin Id`, sample = sample,
              Completeness, Contamination, strain_heterogeneity = `Strain heterogeneity`,
              fasta = file.path(sample_dir, "bins/all_raw_bins", paste0(bin, ".fa")))
}

read_gtdb <- function(sample_dir) {
  file.path(sample_dir, "bins/GTDB_r232", c("gtdbtk.bac120.summary.tsv", "gtdbtk.ar53.summary.tsv")) |>
    keep(file.exists) |>
    map(~ read_tsv(.x, col_types = cols(.default = "c"))) |>
    bind_rows() |>
    select(any_of(c(bin = "user_genome", "classification")))
}

message("Reading CheckM and GTDB results for ", length(samples), " samples")
checkm <- map2(samples, sample_dirs, read_checkm) |> list_rbind()
gtdb <- map(sample_dirs, read_gtdb) |> list_rbind()
if (nrow(gtdb) == 0) gtdb <- tibble(bin = character(), classification = character())

# Taxon key: classification truncated at the rescue rank. Empty ranks are kept, so a bin
# classified only to f__X keys as d__;...;f__X;g__;s__ (truncated at the rescue rank).
# "Unclassified ..." and missing classifications get no key and can't be rescued.
taxon_key <- function(classification) {
  map_chr(str_split(classification, ";"), ~ paste(head(.x, rank_n), collapse = ";"))
}

bins <- checkm |>
  left_join(gtdb, by = "bin") |>
  mutate(classification = na_if(classification, ""),
         taxon_key = if_else(str_detect(classification, "^d__"), taxon_key(classification), NA_character_),
         strain_contam = Contamination * (strain_heterogeneity / 100),
         other_contam = Contamination - strain_contam,
         approx_drep_score = Completeness - 5 * Contamination + strain_contam,
         pass_main = Completeness > thr$min_completeness &
           Contamination < thr$max_contamination &
           other_contam < thr$max_other_contam,
         pass_rescue_floor = Completeness > thr$rescue_min_completeness &
           Contamination < thr$rescue_max_contamination)

####
# Taxon rescue: taxa with no bin passing the main filter keep their best bin above the floor

taxa_with_main <- bins |> filter(pass_main, !is.na(taxon_key)) |> distinct(taxon_key)

rescued <- bins |>
  filter(!pass_main, pass_rescue_floor, !is.na(taxon_key)) |>
  anti_join(taxa_with_main, by = "taxon_key") |>
  group_by(taxon_key) |>
  slice_max(approx_drep_score, n = 1, with_ties = FALSE) |>
  ungroup() |>
  pull(bin)

bins <- bins |>
  mutate(selection = case_when(pass_main ~ "main",
                               bin %in% rescued ~ "rescued",
                               .default = "failed"),
         selection = factor(selection, levels = c("main", "rescued", "failed"))) |>
  select(-pass_main, -pass_rescue_floor) |>
  arrange(selection, desc(approx_drep_score))

selected <- bins |> filter(selection != "failed")

message(sum(bins$selection == "main"), " bins pass the main filter, ",
        sum(bins$selection == "rescued"), " rescued (sole representative of their ",
        thr$rescue_rank, "-level taxon), ", nrow(bins), " bins considered")
message(sum(bins$selection == "main" & is.na(bins$taxon_key)),
        " main-filter bins have no GTDB classification (kept, but no taxon key)")

write_tsv(bins, file.path(arguments$out_dir, "selected_bins.tsv"))

####
# dRep inputs: genomeInfo, linked bins, and a genome path list

selected |>
  transmute(genome = paste0(bin, ".fa"),
            completeness = Completeness,
            contamination = Contamination,
            strain_heterogeneity) |>
  write_csv(file.path(arguments$out_dir, "genome_info.csv"))

unlink(arguments$link_dir, recursive = TRUE)
dir.create(arguments$link_dir, recursive = TRUE)
link_paths <- file.path(arguments$link_dir, paste0(selected$bin, ".fa"))
if (nrow(selected) > 0) {
  linked <- suppressWarnings(file.link(selected$fasta, link_paths))
  # Hard links fail across filesystems, fall back to symlinks
  if (any(!linked)) {
    sym_ok <- file.symlink(normalizePath(selected$fasta[!linked]), link_paths[!linked])
    if (any(!sym_ok)) stop("Could not link bins: ", paste(selected$fasta[!linked][!sym_ok], collapse = ", "))
  }
}
write_lines(link_paths, file.path(arguments$out_dir, "genomes.txt"))

write_lines(c(paste0(names(thr), ": ", unlist(thr)),
              paste0("n_samples: ", length(samples)),
              paste0("n_bins_main: ", sum(bins$selection == "main")),
              paste0("n_bins_rescued: ", sum(bins$selection == "rescued"))),
            file.path(arguments$out_dir, "thresholds_used.yaml"))

####
# QC plots for tuning the project's thresholds

qual_colors <- c(main = "#1b7837", rescued = "#2166ac", failed = "grey60")

p_scatter <- bins |>
  filter(Completeness > 20, Contamination < 100) |>
  mutate(other_contam = pmax(other_contam, 0.01)) |>
  arrange(desc(selection)) |> # draw failed bins first, selected on top
  ggplot(aes(Completeness, other_contam, color = selection, alpha = selection == "failed")) +
  geom_point(size = 0.3) +
  scale_alpha_manual(values = c(`TRUE` = 0.15, `FALSE` = 0.6), guide = "none") +
  geom_vline(xintercept = thr$min_completeness, linetype = "dashed") +
  geom_hline(yintercept = thr$max_other_contam, linetype = "dashed") +
  scale_y_log10(labels = scales::label_number(drop0trailing = TRUE)) +
  scale_color_manual(values = qual_colors) +
  guides(color = guide_legend(override.aes = list(alpha = 1, size = 2))) +
  labs(y = "Non-strain contamination (%)", color = "Selection", caption = "0% plotted at 0.01%",
       subtitle = str_glue("{basename(arguments$project_dir)}: {sum(bins$selection == 'main')} main, ",
                           "{sum(bins$selection == 'rescued')} rescued")) +
  theme_bw()
ggsave(file.path(arguments$out_dir, "qc_quality_scatter.png"), p_scatter, width = 5, height = 3.5, scale = 1.25)

# Taxa recovered vs. completeness (best bin per taxon under the main contamination limits),
# at genus and species level, as in bins_eval_1.Rmd
curves <- map(c("genus", "species"), function(rank) {
  bins |>
    filter(str_detect(classification, "^d__"),
           Contamination < thr$max_contamination, other_contam < thr$max_other_contam) |>
    mutate(taxon = map_chr(str_split(classification, ";"), ~ paste(head(.x, match(rank, ranks)), collapse = ";"))) |>
    group_by(taxon) |>
    summarise(best_comp = max(Completeness), .groups = "drop") |>
    arrange(desc(best_comp)) |>
    mutate(n_taxa = row_number(), rank = rank)
}) |> list_rbind()

p_curves <- ggplot(curves, aes(best_comp, n_taxa, color = rank)) +
  geom_step(direction = "vh", linewidth = 0.8) +
  geom_vline(xintercept = thr$min_completeness, linetype = "dashed") +
  scale_x_continuous(breaks = seq(0, 100, 10)) +
  scale_y_continuous(labels = scales::label_comma()) +
  labs(x = "Minimum completeness (%)", y = "Taxa recovered", color = "Rank",
       subtitle = str_glue("Contamination < {thr$max_contamination}%, non-strain contamination < {thr$max_other_contam}%")) +
  theme_bw()
ggsave(file.path(arguments$out_dir, "qc_taxa_vs_completeness.png"), p_curves, width = 4, height = 2.5, scale = 1.25)
