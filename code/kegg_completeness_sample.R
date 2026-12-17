#!/usr/bin/env Rscript

'Calculate KEGG module completeness for all bins in a sample

Reads KOs from either kofamscan or eggNOG plus the contig->bin mapping produced by
binning, and runs the EBI kegg-pathways-completeness-tool once per batch of bins.
No database required. For kofamscan the anvi\'o relaxed-threshold heuristic picks one KO
per gene; eggNOG KOs are taken as emapper called them.

With --community_out it also writes a community profile: completeness over every KO in
the sample, binned or not. That is the whole assembly\'s gene complement, so it is not
the union of the bins -- unbinned contigs are included.

Usage:
  kegg_completeness_sample.R (--kofam=FILE | --eggnog=FILE) --contig_bins=FILE --sample=NAME --out=FILE --status_out=FILE [options]

Options:
  -k --kofam=FILE            Raw kofamscan output (exec_annotation --format=detail-tsv)
  -n --eggnog=FILE           eggNOG-mapper .emapper.annotations (KEGG_ko column)
  -c --contig_bins=FILE      contig_bins.rds written by standardize_bins.R
  -s --sample=NAME           Sample name, recorded in the output
  -o --out=FILE              Per-bin module completeness table (tsv)
  -u --status_out=FILE       Per-bin status table (tsv), one row per bin
  -m --community_out=FILE    Community module completeness over all sample KOs (tsv)
  -e --give_completeness=PATH  Path to the give_completeness executable [default: ]
  -b --batch_size=N          Bins per give_completeness invocation [default: 500]
  -t --tmp_dir=DIR           Scratch directory for intermediate files [default: ]
  -h --help                  Show this screen
' -> doc

library(docopt)
arguments <- docopt(doc)

# For interactive testing:
# arguments <- list(
#   kofam = "data/omics/metagenomes/samp_8138/kofam_scan/samp_8138_kofam_results.txt",
#   contig_bins = "data/omics/metagenomes/samp_8138/bins/contig_bins.rds",
#   sample = "samp_8138",
#   out = "/tmp/samp_8138_module_completeness.tsv",
#   status_out = "/tmp/samp_8138_status.tsv",
#   give_completeness = "", batch_size = "500", tmp_dir = "")

suppressPackageStartupMessages(source("code/kegg_completeness_funcs.R"))

# docopt gives an unset option with an empty [default: ] a zero-length value, not ""
opt <- function(x) if (length(x) == 0 || is.null(x) || !nzchar(x)) NULL else x

exe <- find_give_completeness(opt(arguments$give_completeness))
tmp_root <- opt(arguments$tmp_dir) %||% Sys.getenv("TMPDIR", unset = tempdir())

message("give_completeness: ", exe, " (", give_completeness_version(exe), ")")
message("sample: ", arguments$sample)

res <- sample_pathway_completeness_files(
  sample = arguments$sample,
  kofam_path = opt(arguments$kofam),
  eggnog_path = opt(arguments$eggnog),
  contig_bins_path = arguments$contig_bins,
  exe = exe,
  batch_size = as.integer(arguments$batch_size),
  tmp_root = tmp_root
)

dir.create(dirname(arguments$out), recursive = TRUE, showWarnings = FALSE)
dir.create(dirname(arguments$status_out), recursive = TRUE, showWarnings = FALSE)

readr::write_tsv(res$completeness, arguments$out)
readr::write_tsv(res$status, arguments$status_out)

community_out <- opt(arguments$community_out)
if (!is.null(community_out)) {
  # res$community is NULL only for a bins = subset run, which this script never does.
  # Fail loudly rather than leave a declared output missing or silently empty.
  if (is.null(res$community)) {
    stop("--community_out was given but no community profile was produced")
  }
  dir.create(dirname(community_out), recursive = TRUE, showWarnings = FALSE)
  readr::write_tsv(res$community, community_out)
  message("community modules: ", nrow(res$community))
}

message("bins: ", nrow(res$status),
        " | modules written: ", nrow(res$completeness))
print(dplyr::count(res$status, status))

# A bin failing the tool is worth failing the rule over; bins with no KOs or no modules
# are ordinary outcomes and are recorded in the status table rather than treated as errors.
failed <- sum(res$status$status == "cli_error")
if (failed > 0) {
  stop(failed, " bin(s) failed give_completeness; see ", arguments$status_out)
}
