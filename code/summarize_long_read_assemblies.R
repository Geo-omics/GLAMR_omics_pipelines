#!/usr/bin/env Rscript

'Summarize and compare the long-read assemblies of one sample and read class

Combines QUAST, the contig info from rename_contigs.R (circularity, myloasm k-mer multiplicity), CheckM2 on long
contigs (strain-chimera check, single-contig genomes), and gene-calling statistics (coding density and protein length,
which drop when indel errors cause frameshifts).

Usage:
  summarize_long_read_assemblies.R --sample=SAMPLE --read_class=CLASS --assembly_dir=DIR --assemblies=LIST --quast=TSV --out=TSV --long_contigs_out=TSV [options]

Options:
  --sample=SAMPLE           Sample name
  --read_class=CLASS        Long-read class
  --assembly_dir=DIR        The sample\'s assembly directory
  --assemblies=LIST         Comma-separated assembly directory names (same order as the QUAST labels)
  --primary=ASSEMBLY        The primary assembly (gets annotation and binning)
  --quast=TSV               QUAST report.tsv
  --min_completeness=N      Single-contig genome completeness threshold [default: 70]
  --max_contamination=N     Single-contig genome contamination threshold [default: 10]
  --out=TSV                 Per-assembly summary
  --long_contigs_out=TSV    Per-contig CheckM2 results for long contigs
  -h --help                 Show this help screen.
' -> doc

library(docopt)
arguments <- docopt(doc)

suppressPackageStartupMessages(library(tidyverse))
`%||%` <- function(x, y) if (is.null(x)) y else x

assemblies <- str_split_1(arguments$assemblies, ",")
asm_dir <- function(a) file.path(arguments$assembly_dir, a)
min_comp <- as.numeric(arguments$min_completeness)
max_cont <- as.numeric(arguments$max_contamination)

# ---- QUAST -------------------------------------------------------------------
quast <- read_tsv(arguments$quast, show_col_types = FALSE, col_types = cols(.default = "c")) %>%
  rename(metric = 1) %>%
  filter(metric %in% c("# contigs", "Total length", "Largest contig", "N50", "N90", "L50", "GC (%)")) %>%
  pivot_longer(-metric, names_to = "assembly", values_to = "value") %>%
  mutate(metric = str_replace_all(metric, "[^A-Za-z0-9]+", "_") %>% str_remove("^_|_$") %>% str_to_lower(),
         value = parse_number(value)) %>%
  pivot_wider(names_from = metric, values_from = value)

# ---- Contig info (circularity, k-mer multiplicity) ---------------------------
contig_info <- map(assemblies, function(a) {
  read_tsv(file.path(asm_dir(a), "contigs_info.tsv"), show_col_types = FALSE, col_types = cols(.default = "c")) %>%
    mutate(assembly = a)
}) %>% bind_rows() %>%
  type_convert(col_types = cols())

# Not every assembler reports every field; add the missing ones as NA
for (col in c("circular", "kmer_mult", "duplicated")) if (!col %in% names(contig_info)) contig_info[[col]] <- NA

contig_summary <- contig_info %>%
  group_by(assembly) %>%
  summarise(
    contigs_circular = if (all(is.na(circular))) NA_integer_ else sum(circular %in% c("Y", "yes", "possibly"), na.rm = TRUE),
    contigs_over_1mb = sum(length >= 1e6, na.rm = TRUE),
    # myloasm: prokaryotic contigs should have k-mer multiplicity near 1.00; > 1.05 on a contig over 1 Mb suggests a
    # chimera of several strains (myloasm QC docs)
    contigs_over_1mb_high_kmer_mult = if (all(is.na(kmer_mult))) NA_integer_ else sum(length >= 1e6 & kmer_mult > 1.05, na.rm = TRUE),
    contigs_duplicated = if (all(is.na(duplicated))) NA_integer_ else sum(duplicated %in% "yes", na.rm = TRUE),
    .groups = "drop")

# ---- CheckM2 on long contigs -------------------------------------------------
long_contigs <- map(assemblies, function(a) {
  read_tsv(file.path(asm_dir(a), "checkm2_long_contigs", "quality_report.tsv"), show_col_types = FALSE) %>%
    mutate(across(any_of(c("Completeness", "Contamination")), as.numeric)) %>%
    mutate(assembly = a, .before = 1)
}) %>% bind_rows() %>%
  mutate(sample = arguments$sample, read_class = arguments$read_class, .before = 1)

long_summary <- long_contigs %>%
  group_by(assembly) %>%
  summarise(long_contigs_checked = n(),
            single_contig_genomes = sum(Completeness >= min_comp & Contamination <= max_cont, na.rm = TRUE),
            long_contigs_contaminated = sum(Contamination > 5, na.rm = TRUE),
            .groups = "drop")

# ---- Gene calls: coding density and protein length ---------------------------
gene_summary <- map(assemblies, function(a) {
  faa <- file.path(asm_dir(a), "proteins", str_glue("{arguments$sample}_PROTEINS.faa"))
  prot <- Biostrings::readAAStringSet(faa)
  contigs <- Biostrings::fasta.seqlengths(file.path(asm_dir(a), "final.contigs.renamed.fa"))
  # Prodigal headers: ">id # start # end # strand # ...;partial=00;..."
  partial <- str_extract(names(prot), "(?<=partial=)[01]{2}")
  tibble(assembly = a,
         genes = length(prot),
         median_protein_length = median(Biostrings::width(prot)),
         coding_density = sum(3 * Biostrings::width(prot)) / sum(contigs),
         pct_partial_genes = round(100 * mean(partial != "00", na.rm = TRUE), 2))
}) %>% bind_rows()

summary_tbl <- quast %>%
  left_join(contig_summary, by = "assembly") %>%
  left_join(long_summary, by = "assembly") %>%
  left_join(gene_summary, by = "assembly") %>%
  mutate(sample = arguments$sample,
         read_class = arguments$read_class,
         primary = assembly == (arguments$primary %||% ""),
         .before = 1)

write_tsv(summary_tbl, arguments$out)
write_tsv(long_contigs, arguments$long_contigs_out)

print(as.data.frame(summary_tbl))
