#!/usr/bin/env Rscript
"Validate Darwin Core Archives built by code/darwin_core/run_edna2obis.sh and summarise OBIS readiness.

Local checks only (no data is sent anywhere). obistools is not in the r_microbiome container, so its core
checks (required fields, eventID linkage, coordinates, depth) are reimplemented here.

Usage:
  validate_dwca.R --export-dir DIR [--glamr-dir DIR]
  validate_dwca.R (-h | --help)

Options:
  --export-dir DIR   glamr_to_faire.R export directory containing dwca_<API>.zip
  --glamr-dir DIR    GLAMR root [default: /nfs/turbo/lsa-kiledal/GLAMR]

Writes to the export directory:
  validation_<API>.tsv      one row per check (status pass/warn/fail, details)
  name_matching_<API>.tsv   per assay: ASVs/occurrences/reads by matched rank
  obis_readiness.tsv        (WoRMS archive) per assay: records, ASVs, and reads by WoRMS match status/habitat
" -> doc

suppressPackageStartupMessages({
  library(tidyverse)
  library(glue)
})
options(warn = 1)
opt <- docopt::docopt(doc)
export_dir <- normalizePath(opt$export_dir)
source(file.path(opt$glamr_dir, "code/lib/amplicon_taxonomy_clean.R"))

read_dwca <- function(zip) {
  tmp <- file.path(tempdir(), tools::file_path_sans_ext(basename(zip)))
  unlink(tmp, recursive = TRUE)
  unzip(zip, exdir = tmp)
  meta <- xml2::read_xml(file.path(tmp, "meta.xml"))
  xml2::xml_ns_strip(meta)
  tables <- xml2::xml_find_all(meta, "//core | //extension")
  out <- map(tables, function(t) {
    loc <- xml2::xml_text(xml2::xml_find_first(t, ".//location"))
    delim <- xml2::xml_attr(t, "fieldsTerminatedBy") %||% ","
    delim <- if (delim %in% c("\\t", "\t")) "\t" else delim
    skip <- as.integer(xml2::xml_attr(t, "ignoreHeaderLines") %||% "1")
    fields <- xml2::xml_find_all(t, ".//field")
    terms <- basename(xml2::xml_attr(fields, "term"))
    idx <- as.integer(xml2::xml_attr(fields, "index"))
    d <- read_delim(file.path(tmp, loc), delim = delim, col_types = cols(.default = "c"), na = c("", "NA"),
                    skip = 0, show_col_types = FALSE)
    # trust the file header when it has names; meta.xml index -> term otherwise
    if (!all(terms %in% names(d)) && length(idx) && max(idx, na.rm = TRUE) < ncol(d)) {
      names(d)[idx + 1] <- terms
    }
    list(type = xml2::xml_name(t), row_type = basename(xml2::xml_attr(t, "rowType")), file = loc, data = d)
  })
  set_names(out, map_chr(out, "row_type"))
}

check <- function(name, ok, details = "", level = "fail") {
  tibble(check = name, status = if (isTRUE(ok)) "pass" else level, details = as.character(details))
}

zips <- Sys.glob(file.path(export_dir, "dwca_*.zip"))
if (!length(zips)) stop(glue("No dwca_*.zip in {export_dir}; run code/darwin_core/run_edna2obis.sh first"))

for (zip in zips) {
  api <- str_match(basename(zip), "dwca_(.+)\\.zip")[, 2]
  message(glue("== {basename(zip)}"))
  a <- read_dwca(zip)
  occ <- a$Occurrence$data
  ev <- a$Event$data
  dna <- a$DNADerivedData$data
  emof <- a$ExtendedMeasurementOrFact$data %||% a$MeasurementOrFact$data
  res <- list()

  res$tables <- check("archive tables", !is.null(occ) && !is.null(dna),
                      paste(names(a), map_int(a, ~ nrow(.x$data)), sep = "=", collapse = ", "))
  req_occ <- c("occurrenceID", "eventID", "basisOfRecord", "scientificName", "occurrenceStatus")
  res$occ_fields <- check("occurrence required fields", all(req_occ %in% names(occ)),
                          paste("missing:", paste(setdiff(req_occ, names(occ)), collapse = ", ")))
  if (!is.null(ev)) {
    req_ev <- c("eventID", "eventDate", "decimalLatitude", "decimalLongitude")
    res$ev_fields <- check("event required fields", all(req_ev %in% names(ev)),
                           paste("missing:", paste(setdiff(req_ev, names(ev)), collapse = ", ")))
    res$ev_link <- check("every occurrence eventID is in the event core", all(occ$eventID %in% ev$eventID),
                         paste(sum(!occ$eventID %in% ev$eventID), "occurrences with unknown eventID"))
    parents <- na.omit(ev$parentEventID)
    res$ev_parent <- check("every parentEventID exists", all(parents %in% ev$eventID),
                           paste(sum(!parents %in% ev$eventID), "dangling parentEventID"))
    loc <- ev %>% filter(!is.na(decimalLatitude) | !is.na(decimalLongitude))
    geo <- if ("decimalLatitude" %in% names(ev)) ev else occ
  } else geo <- occ
  res$occ_unique <- check("occurrenceID unique", !anyDuplicated(occ$occurrenceID),
                          paste(sum(duplicated(occ$occurrenceID)), "duplicates"))
  lat <- suppressWarnings(as.numeric(geo$decimalLatitude)); lon <- suppressWarnings(as.numeric(geo$decimalLongitude))
  has_xy <- !is.na(lat) & !is.na(lon)
  res$coords_range <- check("coordinates within range", all(abs(lat[has_xy]) <= 90 & abs(lon[has_xy]) <= 180))
  res$coords_present <- check("events with coordinates", all(has_xy | is.na(geo$eventDate)),
                              glue("{sum(!has_xy)} of {length(has_xy)} rows lack coordinates (library events inherit from their sample event)"),
                              level = "warn")
  # Great Lakes basin sanity box (catches swapped / unsigned longitudes)
  gl <- has_xy & lat > 40 & lat < 50.5 & lon > -93 & lon < -75
  res$coords_gl <- check("coordinates inside the Great Lakes basin box", all(gl[has_xy]),
                         glue("{sum(has_xy & !gl)} rows outside 40-50.5N, 75-93W"), level = "warn")
  if (all(c("minimumDepthInMeters", "maximumDepthInMeters") %in% names(geo))) {
    dmin <- suppressWarnings(as.numeric(geo$minimumDepthInMeters)); dmax <- suppressWarnings(as.numeric(geo$maximumDepthInMeters))
    res$depth <- check("depth min <= max and >= 0", all((is.na(dmin) | dmin >= 0) & (is.na(dmin) | is.na(dmax) | dmin <= dmax)))
  }
  if ("eventDate" %in% names(geo)) {
    d <- na.omit(geo$eventDate)
    res$dates <- check("eventDate is ISO 8601", all(str_detect(d, "^\\d{4}(-\\d{2}(-\\d{2}(T\\d{2}:\\d{2}(:\\d{2})?([+-]\\d{2}:?\\d{2}|Z)?)?)?)?(/.*)?$")),
                       paste(head(d[!str_detect(d, "^\\d{4}")], 3), collapse = "; "))
  }
  # reads: organismQuantity sums to sampleSizeValue per library event
  if (all(c("organismQuantity", "sampleSizeValue") %in% names(occ))) {
    rs <- occ %>% group_by(eventID) %>%
      summarise(q = sum(as.numeric(organismQuantity)), n = suppressWarnings(as.numeric(first(sampleSizeValue))), .groups = "drop")
    res$reads <- check("organismQuantity sums to sampleSizeValue per event", all(abs(rs$q - rs$n) < 1e-6, na.rm = TRUE),
                       paste(sum(abs(rs$q - rs$n) >= 1e-6, na.rm = TRUE), "events differ"))
  }
  # DNA extension
  if (!is.null(dna)) {
    res$dna_link <- check("every DNA-derived row has an occurrence", all(dna$occurrenceID %in% occ$occurrenceID))
    res$dna_cover <- check("every occurrence has a DNA-derived row", all(occ$occurrenceID %in% dna$occurrenceID),
                           paste(sum(!occ$occurrenceID %in% dna$occurrenceID), "occurrences without DNA_sequence"))
    if ("DNA_sequence" %in% names(dna)) {
      j <- dna %>% transmute(md5 = str_extract(occurrenceID, "[0-9a-f]{32}$"), DNA_sequence) %>%
        filter(!is.na(md5)) %>% distinct()
      if (nrow(j)) {
        ok <- asv_md5(j$DNA_sequence) == j$md5
        res$md5 <- check("ASV MD5 in occurrenceID matches DNA_sequence", all(ok), paste(sum(!ok), "mismatches"))
      }
    }
    for (f in c("target_gene", "pcr_primer_forward", "pcr_primer_reverse", "otu_db", "seq_meth")) {
      if (f %in% names(dna)) res[[f]] <- check(glue("DNA-derived {f} filled"), all(!is.na(dna[[f]])),
                                               paste(sum(is.na(dna[[f]])), "empty"), level = "warn")
      else res[[f]] <- check(glue("DNA-derived {f} present"), FALSE, "column missing", level = "warn")
    }
  }
  if (!is.null(emof)) res$emof <- check("eMoF rows link to events/occurrences",
                                        all(na.omit(emof$eventID) %in% c(ev$eventID, occ$eventID)),
                                        paste(nrow(emof), "eMoF rows"))
  vt <- bind_rows(res)
  write_tsv(vt, file.path(export_dir, glue("validation_{api}.tsv")))
  print(vt, n = Inf, width = 200)

  # name matching summary per assay
  assay_of <- dna %>% select(occurrenceID, any_of(c("target_gene", "target_subfragment"))) %>%
    left_join(occ %>% select(occurrenceID, eventID), by = "occurrenceID")
  nm <- occ %>%
    mutate(assay = str_match(occurrenceID, "^[^:]+:([^:]+):")[, 2] %>% coalesce(eventID),
           asv = str_extract(occurrenceID, "[0-9a-f]{32}$"),
           rank = coalesce(str_to_lower(taxonRank), "none"),
           reads = as.numeric(organismQuantity),
           unmatched = str_detect(str_to_lower(scientificName %||% ""), "incertae sedis") | is.na(scientificName))
  name_sum <- nm %>%
    mutate(rank = if_else(unmatched, "unmatched (incertae sedis)", rank)) %>%
    group_by(assay, rank) %>%
    summarise(asvs = n_distinct(asv), occurrences = n(), reads = sum(reads, na.rm = TRUE), .groups = "drop") %>%
    group_by(assay) %>% mutate(pct_reads = round(100 * reads / sum(reads), 1)) %>% ungroup() %>%
    arrange(assay, desc(reads))
  write_tsv(name_sum, file.path(export_dir, glue("name_matching_{api}.tsv")))
  message(glue("name matching ({api}):")); print(name_sum)

  # OBIS readiness from the WoRMS mapping audit
  if (api == "WoRMS") {
    info_f <- Sys.glob(file.path(export_dir, "edna2obis_WoRMS", "*", "taxa_mapping_INFO_WoRMS.xlsx"))
    if (length(info_f)) {
      info <- readxl::read_excel(info_f[1], col_types = "text") %>%
        filter(str_to_upper(selected_match) == "TRUE") %>%
        distinct(verbatimIdentification, .keep_all = TRUE) %>%
        select(verbatimIdentification, environment, scientificNameID_sel = any_of("scientificNameID"))
      env_class <- function(e) {
        e <- coalesce(str_to_lower(e), "")
        case_when(e == "" | e == "na" ~ "no habitat flag",
                  str_detect(e, "marine") ~ "marine (kept by OBIS)",
                  str_detect(e, "brackish") ~ "brackish (kept by OBIS)",
                  str_detect(e, "freshwater") ~ "freshwater only (flagged not_marine)",
                  str_detect(e, "terrestrial") ~ "terrestrial only (flagged not_marine)",
                  TRUE ~ e)
      }
      rd <- nm %>%
        left_join(info, by = "verbatimIdentification") %>%
        mutate(status = case_when(unmatched ~ "unmatched -> Biota incertae sedis (kept by OBIS)",
                                  TRUE ~ env_class(environment)))
      ready <- rd %>% group_by(assay, status) %>%
        summarise(asvs = n_distinct(asv), occurrences = n(), reads = sum(reads, na.rm = TRUE), .groups = "drop") %>%
        group_by(assay) %>% mutate(pct_occurrences = round(100 * occurrences / sum(occurrences), 1)) %>% ungroup() %>%
        arrange(assay, desc(occurrences))
      write_tsv(ready, file.path(export_dir, "obis_readiness.tsv"))
      message("OBIS readiness (WoRMS habitat of the selected match):"); print(ready)
    }
  }
}
