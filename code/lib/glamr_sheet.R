# Helpers for reading the GLAMR master sample sheet (Great_Lakes_Omics_Datasets on Google Drive).
#
# The Drive copy is the only source of truth. These helpers download a snapshot of it and read tabs from that
# snapshot; they never write to Drive.
#
#   source(file.path(glamr_dir, "code/lib/glamr_sheet.R"))
#   xlsx <- download_glamr_sheet("data/darwin_core/set_129_20261117/source")
#   sheet <- read_glamr_sheet(xlsx)

suppressPackageStartupMessages({
  library(dplyr)
  library(stringr)
})

glamr_sheet_id <- "1z2IajV0Ay1lRjH9d0ibNBuf8PY0IbtEz"
glamr_sheet_key <- "~/GLAMR/.secrets/glamr-425619-f6508150aa53.json"   # same service account as code/postgres.Rmd

glamr_na_values <- c("", "NA", "NF", "na", "N/A", "n/a", "nan", "NaN", "NULL", "not provided", "not applicable")

#' Squish whitespace and turn GLAMR's NA spellings (NA, NF, ...) into real NAs.
clean_chr <- function(x) {
  x <- str_squish(as.character(x))
  if_else(x %in% glamr_na_values, NA_character_, x)
}

#' Download the master sheet from Drive as xlsx into dir. Returns the local path.
download_glamr_sheet <- function(dir, key = glamr_sheet_key, id = glamr_sheet_id) {
  dir.create(dir, recursive = TRUE, showWarnings = FALSE)
  dest <- file.path(dir, "Great_Lakes_Omics_Datasets.xlsx")
  googledrive::drive_deauth()
  googledrive::drive_auth(path = path.expand(key))
  googledrive::drive_download(googledrive::as_id(id), path = dest, overwrite = TRUE)
  dest
}

#' Read the tabs used by exporters. Everything is read as text; numeric parsing is left to callers.
read_glamr_sheet <- function(xlsx) {
  rd <- function(sheet, ...) readxl::read_excel(xlsx, sheet = sheet, col_types = "text", guess_max = 5000, ...) %>%
    select(-matches("^\\.\\.\\.\\d+$"))
  tabs <- readxl::excel_sheets(xlsx)
  list(
    samples    = rd("samples") %>% filter(!is.na(SampleID)),
    sequencing = rd("sequencing") %>% filter(!is.na(SeqSampleID)),
    studies    = rd("studiesdatasets", range = readxl::cell_cols("A:W")) %>% filter(!is.na(dataset)),
    papers     = if ("papers" %in% tabs) rd("papers") %>% filter(!is.na(PaperID)) else NULL,
    units      = rd("metadata_units_and_notes") %>% filter(!is.na(Column_name)),
    primers    = rd("primer_name_and_sequences") %>% filter(!is.na(primer_name)),
    sites      = if ("sampling_sites" %in% tabs) rd("sampling_sites") else NULL
  )
}

#' ISO 8601 date/time from the various collection_date spellings in the sheet.
#' Keeps the time when one is recorded (GLAMR does not record time zones, so none is added).
format_iso_datetime <- function(x) {
  x <- clean_chr(x)
  # Excel serial dates sneak in when a cell was typed as a number
  serial <- !is.na(x) & str_detect(x, "^\\d{5}(\\.\\d+)?$")
  out <- x
  out[serial] <- format(as.POSIXct(as.numeric(x[serial]) * 86400, origin = "1899-12-30", tz = "UTC"), "%Y-%m-%dT%H:%M")
  out <- str_replace(out, "^(\\d{4}-\\d{2}-\\d{2})[ T](\\d{2}:\\d{2})(:\\d{2})?.*$", "\\1T\\2\\3")
  out <- str_remove(out, "T00:00(:00)?$")
  us <- !is.na(out) & str_detect(out, "^\\d{1,2}/\\d{1,2}/\\d{4}$")
  out[us] <- format(as.Date(out[us], "%m/%d/%Y"))
  slash <- !is.na(out) & str_detect(out, "^\\d{4}/\\d{1,2}/\\d{1,2}$")
  out[slash] <- format(as.Date(out[slash], "%Y/%m/%d"))
  out
}

#' Most common non-NA value (ties: first seen).
mode_chr <- function(x) {
  x <- x[!is.na(x)]
  if (!length(x)) return(NA_character_)
  names(sort(table(factor(x, levels = unique(x))), decreasing = TRUE))[1]
}
