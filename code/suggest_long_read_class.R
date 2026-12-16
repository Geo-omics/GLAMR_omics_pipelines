#!/usr/bin/env Rscript

'Suggest (and optionally check) the long-read class of a read set

Compares nanoq read statistics, FASTQ headers (ONT basecaller model, PacBio read naming), and the SRA platform
(from long_read_info.yaml) with the profiles in config/long_read_profiles.yaml. Without --declared it only suggests a
class (useful when filling sequencing_type in the sample sheet); with --declared it checks the declared class and
exits with an error on a mismatch (unless --mode=warn).

Usage:
  suggest_long_read_class.R --stats=JSON --headers=TXT --profiles=YAML [options]

Options:
  --stats=JSON        nanoq --stats --json output for the reads
  --headers=TXT       FASTQ header lines (e.g. the first 1000)
  --profiles=YAML     config/long_read_profiles.yaml
  --declared=CLASS    The declared read class to check
  --info=YAML         The sample\'s reads/long_read_info.yaml (SRA platform and instrument, if any)
  --sample=SAMPLE     Sample name, for messages [default: sample]
  --mode=MODE         fail or warn on a mismatch [default: fail]
  --out=TSV           Write the result table here (otherwise printed)
  -h --help           Show this help screen.
' -> doc

library(docopt)
arguments <- docopt(doc)

suppressPackageStartupMessages(library(tidyverse))
`%||%` <- function(x, y) if (is.null(x)) y else x

# One row per read class; median_q is [min, max] or absent (no quality check)
profiles <- yaml::read_yaml(arguments$profiles) %>%
  imap_dfr(~tibble(read_class = .y,
                   platform = .x$platform,
                   min_median_q = as.numeric(.x$median_q[1] %||% NA),
                   max_median_q = as.numeric(.x$median_q[2] %||% NA)))

stats <- jsonlite::read_json(arguments$stats)
headers <- read_lines(arguments$headers) %>% str_remove("^@")

info <- if (!is.null(arguments$info) && file.exists(arguments$info)) yaml::read_yaml(arguments$info) else list()

median_q <- as.numeric(stats$median_quality)
pct_q20 <- if (stats$reads > 0) 100 * as.numeric(stats$quality_thresholds[["20"]] %||% NA) / stats$reads else NA_real_

# ---- Evidence from headers ---------------------------------------------------
# ONT (MinKNOW/Guppy/Dorado): "<uuid> runid=... ch=... start_time=... [basecall_]model_version_id=..."
# PacBio: "m64012_190920_173625/1234/ccs" (HiFi/CCS) or "m54006_.../1234/0_5000" (CLR subreads)
model <- headers %>% str_extract("(?<=model_version_id=)\\S+") %>% na.omit() %>% first(default = NA_character_)
ont_header <- mean(str_detect(headers, "runid=|\\bch=|start_time=|flow_cell_id=|\\b[0-9a-f]{8}-[0-9a-f]{4}-[0-9a-f]{4}-[0-9a-f]{4}-[0-9a-f]{12}\\b")) > 0.5
# (Revio/Sequel IIe movie names have a cell suffix, e.g. m84057_260625_021943_s4)
pacbio_ccs <- mean(str_detect(headers, "^m[0-9a-z]+_[0-9]+_[0-9]+(_s[0-9]+)?/[0-9]+/ccs")) > 0.5
pacbio_subread <- mean(str_detect(headers, "^m[0-9a-z]+_[0-9]+_[0-9]+(_s[0-9]+)?/[0-9]+/[0-9]+_[0-9]+")) > 0.5

sra_platform <- toupper(paste(info$platform %||% "", info$instrument_model %||% ""))

header_platform <- case_when(
  ont_header ~ "ont",
  pacbio_ccs | pacbio_subread ~ "pacbio",
  str_detect(sra_platform, "NANOPORE") ~ "ont",
  str_detect(sra_platform, "PACBIO") ~ "pacbio",
  .default = NA_character_
)

# Quality values that carry no information (e.g. all "!" in old CLR data, or a single fixed value) can't be used
# (nanoq's top_qualities only lists the best few reads, so compare the mean and median instead: they're identical when
# every read has the same quality)
mean_q <- as.numeric(stats$mean_quality)
flat_quality <- !is.na(median_q) && (median_q <= 1 || (abs(mean_q - median_q) < 0.01 && length(unique(unlist(stats$top_qualities))) == 1))

# ---- Suggest a class ---------------------------------------------------------
suggested <- case_when(
  !is.na(model) & str_detect(model, "r10") ~ "ont-r10",
  !is.na(model) & str_detect(model, "r9") & str_detect(model, "sup|hac") ~ "ont-r9-sup",
  !is.na(model) & str_detect(model, "r9") ~ "ont-r9",
  header_platform %in% "ont" & !is.na(median_q) & median_q >= 17 ~ "ont-r10",
  header_platform %in% "ont" & !is.na(median_q) & median_q >= 12 ~ "ont-r9-sup",
  header_platform %in% "ont" ~ "ont-r9",
  pacbio_subread ~ "pacbio-clr",
  header_platform %in% "pacbio" & flat_quality ~ "pacbio-clr",
  header_platform %in% "pacbio" & !is.na(median_q) & median_q >= 20 ~ "pacbio-hifi",
  header_platform %in% "pacbio" ~ "pacbio-clr",
  # No platform evidence (e.g. SRA-renamed or simulated reads): fall back on quality alone
  !flat_quality & !is.na(median_q) & median_q >= 25 ~ "pacbio-hifi",
  .default = NA_character_
)

# ---- Check the declared class --------------------------------------------------
problems <- character()
declared <- arguments$declared
if (!is.null(declared)) {
  prof <- profiles %>% filter(read_class == declared)
  if (nrow(prof) == 0) {
    problems <- c(problems, str_glue("declared class {declared} is not in {arguments$profiles}"))
  } else {
    if (!is.na(header_platform) && header_platform != prof$platform) {
      problems <- c(problems, str_glue("reads look like {header_platform} (headers/SRA platform), but {declared} is a {prof$platform} class"))
    }
    if (!is.na(prof$min_median_q) && !is.na(prof$max_median_q)) {
      if (flat_quality) {
        problems <- c(problems, str_glue("quality values are uninformative (median Q {median_q}), but {declared} expects median Q {prof$min_median_q}-{prof$max_median_q}"))
      } else if (is.na(median_q) || median_q < prof$min_median_q || median_q > prof$max_median_q) {
        problems <- c(problems, str_glue("median read quality is Q{round(median_q, 1)}, outside the {declared} range of Q{prof$min_median_q}-{prof$max_median_q}"))
      }
    }
    if (!is.na(model) && !is.na(suggested) && str_detect(suggested, "^ont") && suggested != declared) {
      problems <- c(problems, str_glue("the basecaller model in the headers ({model}) suggests {suggested}"))
    }
  }
}

status <- case_when(is.null(declared) ~ "suggestion_only",
                    length(problems) == 0 ~ "pass",
                    arguments$mode == "warn" ~ "warn",
                    .default = "fail")

result <- tibble(
  sample = arguments$sample,
  declared_class = declared %||% NA_character_,
  suggested_class = suggested,
  status = status,
  reads = stats$reads,
  bases = stats$bases,
  read_n50 = stats$n50,
  median_length = stats$median_length,
  median_quality = median_q,
  pct_reads_q20 = round(pct_q20, 2),
  flat_quality = flat_quality,
  header_platform = header_platform,
  basecall_model = model,
  sra_platform = str_trim(sra_platform),
  problems = paste(problems, collapse = "; ")
)

print(as.data.frame(t(result)))

if (status == "fail") {
  stop(str_glue("{arguments$sample}: reads don't look like {declared}: {result$problems}. ",
                "Suggested class: {coalesce(suggested, 'unknown')}. Fix sequencing_type in the sample sheet and re-import, ",
                "or set long_read_class_check: warn to proceed anyway."), call. = FALSE)
}
if (status == "warn") warning(result$problems, call. = FALSE)

if (!is.null(arguments$out)) write_tsv(result, arguments$out)
