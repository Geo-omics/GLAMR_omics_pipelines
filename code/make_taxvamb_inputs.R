#!/usr/bin/env Rscript

'Build the taxonomy and abundance inputs TaxVAMB needs from GLAMR outputs

Converts the MMseqs2 GTDB contig LCA table into VAMB 5 taxonomy format, and the
MetaBAT-style CoverM contig coverage table into VAMB 5 abundance TSV format, so
`vamb bin taxvamb` can run without re-making the binning BAMs.

VAMB 5 is strict about both files (see vamb/taxonomy.py and vamb/parsebam.py):
  * taxonomy  - header must be exactly "contigs\\tpredictions", exactly 2 tab-separated
                columns, lineage semicolon-separated, and every contig that survives
                VAMB\'s --minlength filter must appear exactly once. An empty prediction
                is how an unclassified contig is represented.
  * abundance - first header field must be exactly "contigname", and the rows are matched
                against the FASTA POSITIONALLY: one row per contig, in FASTA order,
                including the short contigs VAMB will drop. VAMB then verifies a hash of
                the retained contig names, so the order has to be right or it aborts.

Usage:
  make_taxvamb_inputs.R --contigs=CONTIGS --coverage=COVERAGE --lca=LCA --out_taxonomy=OUT_TAXONOMY --out_abundance=OUT_ABUNDANCE [options]

Options:
  --contigs=CONTIGS              Renamed assembly fasta (defines contig order)
  --coverage=COVERAGE            MetaBAT-style CoverM coverage table (metabat_style_contig_coverage.tsv)
  --lca=LCA                      MMseqs2 easy-taxonomy contig LCA table ({sample}_contig_lca.tsv)
  --out_taxonomy=OUT_TAXONOMY    Output taxonomy file for vamb --taxonomy
  --out_abundance=OUT_ABUNDANCE  Output abundance file for vamb --abundance_tsv
  -h --help                      Show this help screen.
' -> doc

library(docopt)

arguments <- docopt(doc)

###########################
### Script starts here ####
###########################

library(tidyverse, quietly = TRUE)

# Contig order comes from the fasta, because VAMB matches the abundance rows positionally.
contig_order <- Biostrings::fasta.seqlengths(arguments$contigs) %>%
  names() %>%
  str_remove(" .*") %>%
  tibble(contig = .) %>%
  mutate(contig_index = row_number())

## ---- taxonomy ----------------------------------------------------------------------
# easy-taxonomy writes the LCA table without a header. With --tax-lineage 1 the columns are:
# query, taxid, rank, name, frags retained, frags assigned, frags agreeing, support, lineage
lca <- read_tsv(arguments$lca,
                col_names = c("contig", "taxid", "rank", "name", "n_frags",
                              "n_assigned", "n_agree", "support", "lineage"),
                col_types = cols(.default = col_character())) %>%
  select(contig, lineage) %>%
  distinct(contig, .keep_all = TRUE)

# Keep only the seven canonical GTDB ranks. MMseqs sometimes prefixes the lineage with
# unranked entries ("-_root", "-_cellular organisms"), which would both break VAMB's
# 7-rank canonical check and give a name whose rank depends on how deep the lineage goes.
canonical_lineage <- function(lineage) {
  map_chr(lineage, function(l) {
    if (is.na(l) || l == "") return("")
    str_split_1(l, ";") %>%
      str_subset("^[dpcofgs]_") %>%
      paste(collapse = ";")
  })
}

taxonomy <- contig_order %>%
  left_join(lca, by = "contig") %>%
  arrange(contig_index) %>%
  transmute(contigs = contig,
            predictions = canonical_lineage(lineage))

stopifnot(nrow(taxonomy) == nrow(contig_order),
          !any(duplicated(taxonomy$contigs)))

# write_tsv would quote the lineages; VAMB splits on tabs and semicolons and wants them raw.
write_lines("contigs\tpredictions", arguments$out_taxonomy)
write_lines(paste(taxonomy$contigs, taxonomy$predictions, sep = "\t"),
            arguments$out_taxonomy, append = TRUE)

## ---- abundance ---------------------------------------------------------------------
# MetaBAT-style columns: contigName, contigLen, totalAvgDepth, then a mean and a variance
# column per BAM. VAMB wants just the per-sample means.
coverage <- read_tsv(arguments$coverage, show_col_types = FALSE)

depth_cols <- colnames(coverage) %>%
  setdiff(c("contigName", "contigLen", "totalAvgDepth")) %>%
  str_subset("-var$", negate = TRUE)

# "final.contigs.renamed.fa.samp_7189_fwd.fastq.gz.bam" -> "samp_7189"
sample_names <- depth_cols %>%
  str_remove("^.*\\.fa\\.") %>%
  str_remove("_(fwd|rev)\\.fastq\\.gz\\.bam$") %>%
  str_remove("\\.bam$")

abundance <- coverage %>%
  select(contigname = contigName, all_of(depth_cols)) %>%
  rename_with(~ sample_names, all_of(depth_cols)) %>%
  right_join(contig_order, by = c("contigname" = "contig")) %>%
  arrange(contig_index) %>%
  select(-contig_index)

if (any(is.na(abundance[-1]))) {
  stop("Some contigs are missing from ", arguments$coverage,
       ". VAMB matches abundance rows to the fasta positionally, so every contig needs a row.")
}
stopifnot(nrow(abundance) == nrow(contig_order),
          identical(abundance$contigname, contig_order$contig))

write_tsv(abundance, arguments$out_abundance)

message("Wrote ", nrow(taxonomy), " contigs: ",
        sum(taxonomy$predictions != ""), " with a GTDB lineage, ",
        length(sample_names), " abundance columns")
