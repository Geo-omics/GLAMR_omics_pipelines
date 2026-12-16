#!/usr/bin/env Rscript
'Push GLAMR metagenome samples to the GLOS Seagull API.

Seagull models data as "platforms" (fixed sites, pre-created by GLOS) holding "obs datasets".
Each GLAMR sample becomes one obs dataset on the platform of its GLAMR sampling site. Sites and
sample->site assignments live in the master GLAMR sheet (tabs `sampling_sites` and
`seagull_site_assignments`); this script never edits the master, it writes TSVs to paste in.

Commands:
  assign-sites  Assign samples to sites. Existing assignments never change; new samples join a
                matching NOAA_Site, else the nearest site within the cutoff, else new sites are made
                by greedy clustering anchored only on public samples (or also on the current batch
                when private samples are allowed). Writes new_sampling_sites.tsv, new_site_assignments.tsv,
                and platform_requests.tsv.
  push          Pre-flight check samples (privacy, site, platform, data, already loaded, parameters),
                build their Seagull CSV records, and with --execute POST them. Dry run by default.
  status        List GLAMR datasets already in Seagull and flag duplicates.

Usage:
  seagull_push.R assign-sites [--samples=<ids> | --studies=<ids>] [--allow-private] [options]
  seagull_push.R push (--samples=<ids> | --studies=<ids>) [--staging] [--execute] [--allow-private] [--retry-unconfirmed] [options]
  seagull_push.R status [--staging] [options]
  seagull_push.R -h | --help

Options:
  -h --help             Show this help.
  --samples=<ids>       Comma-separated SampleIDs, or a file with one SampleID per line.
  --studies=<ids>       Comma-separated StudyIDs (e.g. set_17,set_36), or a file with one per line.
  --allow-private       Allow samples from private studies; they may then also anchor new sites.
  --staging             Use the Seagull staging API and the seagull_staging_platform IDs.
  --execute             Actually POST to Seagull (otherwise push is a dry run).
  --retry-unconfirmed   Re-push samples whose earlier POST timed out and never showed up in Seagull.
  --cutoff-km=<km>      Max distance (km) to join an existing site or a new cluster [default: 5].
  --out=<dir>           Output directory, relative to the GLAMR dir [default: data/seagull].
  --glamr-dir=<dir>     GLAMR root directory [default: ~/GLAMR].
  --master=<xlsx>       Use this local copy of the master sheet instead of downloading it from Drive.
' -> doc

suppressPackageStartupMessages({
  library(docopt)
  library(tidyverse)
  library(DBI)
})

args <- docopt(doc)

# ---- Constants ---------------------------------------------------------------------------------
MASTER_DRIVE_ID <- "1z2IajV0Ay1lRjH9d0ibNBuf8PY0IbtEz"
SERVICE_ACCOUNT_JSON <- ".secrets/glamr-425619-f6508150aa53.json"
API <- list(
  production = list(base = "https://seagull-api.glos.org/api/v1",
                    key_file = ".secrets/seagull_api_key",
                    platform_col = "seagull_platform"),
  staging = list(base = "https://staging-seagull-api.glos.org/api/v1",
                 key_file = ".secrets/seagull_staging_api_key",
                 platform_col = "seagull_staging_platform")
)
MISSING_VALUES <- c("", "NA", "NF", "ND", "na", "N/A", "n/a")
ORG_ID_REGEX <- "^GLAMR\\.(samp_[0-9]+)__"

glamr_dir <- normalizePath(path.expand(args$glamr_dir))
setwd(glamr_dir)
env_name <- if (isTRUE(args$staging)) "staging" else "production"
api <- API[[env_name]]
cutoff_km <- as.numeric(args$cutoff_km)
command <- c("assign-sites", "push", "status")[c(args$`assign-sites`, args$push, args$status)]

run_id <- format(Sys.time(), "%Y%m%d_%H%M%S")
out_root <- args$out
run_dir <- file.path(out_root, "runs", str_glue("{run_id}_{command}{if (isTRUE(args$staging)) '_staging' else ''}"))
dir.create(run_dir, recursive = TRUE, showWarnings = FALSE)
ledger_path <- file.path(out_root, "push_log.tsv")

msg <- function(...) message(str_glue(..., .envir = parent.frame()))
msg("seagull_push.R {command} ({env_name}) -> {run_dir}")

# ---- Helpers -----------------------------------------------------------------------------------
na_if_missing <- function(x) {
  x <- as.character(x)
  x[str_trim(x) %in% MISSING_VALUES] <- NA
  x
}
as_flag <- function(x) toupper(str_trim(as.character(x))) %in% c("TRUE", "T", "YES", "Y", "1")
sample_num <- function(id) suppressWarnings(as.numeric(str_extract(id, "(?<=^samp_)[0-9]+$")))

read_id_arg <- function(x) {
  if (is.null(x)) return(NULL)
  ids <- if (file.exists(x)) read_lines(x) else str_split_1(x, ",")
  ids <- str_trim(ids)
  unique(ids[ids != "" & !str_starts(ids, "#")])
}

# Collection dates are local (US/Eastern) clock times; Seagull wants UTC.
parse_collection_time <- function(x) {
  if (inherits(x, "POSIXct")) return(lubridate::force_tz(x, "US/Eastern") %>% lubridate::with_tz("UTC"))
  x <- na_if_missing(x)
  serial <- suppressWarnings(as.numeric(x))
  out <- suppressWarnings(lubridate::parse_date_time(x, orders = c("Ymd HMS", "Ymd HM", "Ymd"),
                                                     tz = "US/Eastern", exact = FALSE))
  from_serial <- !is.na(serial) & serial > 20000 & serial < 80000 # Excel date serials
  out[from_serial] <- lubridate::force_tz(as.POSIXct(serial[from_serial] * 86400, origin = "1899-12-30", tz = "UTC"),
                                          "US/Eastern")
  lubridate::with_tz(out, "UTC")
}

read_secret <- function(path) {
  if (!file.exists(path)) stop(str_glue("Missing secret file: {file.path(glamr_dir, path)}"))
  str_trim(read_file(path))
}

haversine_km <- function(lon1, lat1, lon2, lat2) {
  geosphere::distm(cbind(lon1, lat1), cbind(lon2, lat2), fun = geosphere::distHaversine) / 1000
}

write_out <- function(df, name) {
  path <- file.path(run_dir, name)
  write_tsv(df, path, na = "")
  msg("  wrote {path} ({nrow(df)} rows)")
  invisible(path)
}

# ---- Load the master sheet ---------------------------------------------------------------------
load_master <- function() {
  master <- args$master
  if (is.null(master)) {
    master <- file.path(run_dir, "Great_Lakes_Omics_Datasets.xlsx")
    googledrive::drive_auth(path = SERVICE_ACCOUNT_JSON)
    googledrive::local_drive_quiet()
    googledrive::drive_download(googledrive::as_id(MASTER_DRIVE_ID), path = master, overwrite = TRUE)
    msg("Downloaded master sheet from Drive")
  } else {
    msg("Using local master sheet {master} (not refreshed from Drive)")
  }
  rd <- function(sheet, ...) suppressMessages(readxl::read_excel(master, sheet = sheet, guess_max = 100000, ...))

  biosamples <- rd("samples")
  sequencing <- rd("sequencing")
  studies <- rd("studiesdatasets", col_types = "text") %>% filter(!is.na(dataset))
  sites <- rd("sampling_sites") %>%
    filter(!is.na(glamr_sampling_site)) %>%
    mutate(across(c(lat, lon, seagull_platform, seagull_staging_platform), as.numeric))
  assignments <- rd("seagull_site_assignments", col_types = "text") %>% filter(!is.na(SampleID))

  private_studies <- studies %>%
    mutate(private = na_if_missing(private),
           is_private = !is.na(private) & toupper(private) != "FALSE") %>%
    select(StudyID = dataset, private, is_private)

  samples <- sequencing %>%
    transmute(SampleID = SeqSampleID, BioSampleID, sample_type, DatasetID) %>%
    filter(!is.na(SampleID)) %>%
    left_join(biosamples %>% filter(!is.na(SampleID)) %>% distinct(SampleID, .keep_all = TRUE) %>% rename(BioSampleID = SampleID),
              by = "BioSampleID", na_matches = "never") %>%
    mutate(StudyID = coalesce(StudyID, DatasetID),
           lat = suppressWarnings(as.numeric(na_if_missing(lat))),
           lon = suppressWarnings(as.numeric(na_if_missing(lon))),
           lat = if_else(between(lat, -90, 90), lat, NA_real_),
           lon = if_else(between(lon, -180, 180), lon, NA_real_),
           NOAA_Site = na_if_missing(NOAA_Site),
           is_control = as_flag(is_blank_neg_control) | as_flag(is_mock_community_or_pos_control),
           timestamp = parse_collection_time(collection_date),
           sample_num = sample_num(SampleID)) %>%
    left_join(private_studies, by = "StudyID") %>%
    mutate(is_private = coalesce(is_private, FALSE))

  dup_ids <- samples$SampleID[duplicated(samples$SampleID)]
  if (length(dup_ids)) msg("WARNING: duplicated SampleIDs in master (first row kept): {paste(head(unique(dup_ids), 10), collapse = ', ')}")
  samples <- distinct(samples, SampleID, .keep_all = TRUE)

  list(samples = samples, sites = sites, assignments = assignments, studies = studies)
}

resolve_batch <- function(samples) {
  sample_ids <- read_id_arg(args$samples)
  study_ids <- read_id_arg(args$studies)
  if (is.null(sample_ids) && is.null(study_ids)) return(NULL)
  if (!is.null(study_ids)) {
    unknown <- setdiff(study_ids, samples$StudyID)
    if (length(unknown)) stop(str_glue("Unknown StudyID(s): {paste(unknown, collapse = ', ')}"))
    batch <- samples %>% filter(StudyID %in% study_ids, sample_type == "metagenome", !is_control)
  } else {
    unknown <- setdiff(sample_ids, samples$SampleID)
    if (length(unknown)) stop(str_glue("Unknown SampleID(s): {paste(unknown, collapse = ', ')}"))
    batch <- samples %>% filter(SampleID %in% sample_ids)
    skipped <- batch %>% filter(sample_type != "metagenome" | is_control)
    if (nrow(skipped)) msg("Skipping {nrow(skipped)} non-metagenome or control sample(s): {paste(skipped$SampleID, collapse = ', ')}")
    batch <- batch %>% filter(sample_type == "metagenome", !is_control)
  }
  msg("Batch: {nrow(batch)} metagenome sample(s) from {n_distinct(batch$StudyID)} study/studies")
  batch
}

# ---- Site assignment ---------------------------------------------------------------------------
# Returns one row per sample with a site (or NA) and how it was assigned, plus any new sites.
assign_sites <- function(master, batch_ids = character(), allow_private = FALSE) {
  sites <- master$sites %>% filter(!is.na(lat), !is.na(lon))
  samples <- master$samples %>% filter(!is_control)

  # 1. Existing assignments are permanent
  existing <- master$assignments %>%
    distinct(SampleID, .keep_all = TRUE) %>%
    transmute(SampleID, site = clustered_site, site_source = "existing assignment")

  todo <- samples %>%
    filter(!SampleID %in% existing$SampleID, !is.na(lat), !is.na(lon)) %>%
    mutate(anchor_ok = !is_private | (allow_private & SampleID %in% batch_ids))

  # 2. Samples whose NOAA_Site is a defined site (transect codes like T3 are not sites)
  by_noaa <- todo %>%
    filter(!is.na(NOAA_Site), !str_detect(NOAA_Site, "^T[0-9]+$"), NOAA_Site %in% sites$glamr_sampling_site) %>%
    transmute(SampleID, site = NOAA_Site, site_source = "NOAA_Site")
  todo <- todo %>% filter(!SampleID %in% by_noaa$SampleID)

  # 3. Nearest existing site within the cutoff (computed on unique locations)
  locs <- todo %>% distinct(lat, lon)
  by_nearest <- tibble(SampleID = character(), site = character(), site_source = character(), dist_km = numeric())
  if (nrow(locs) && nrow(sites)) {
    d <- haversine_km(locs$lon, locs$lat, sites$lon, sites$lat)
    nearest <- apply(d, 1, which.min)
    locs <- locs %>% mutate(site = sites$glamr_sampling_site[nearest], dist_km = d[cbind(seq_along(nearest), nearest)])
    by_nearest <- todo %>%
      inner_join(locs %>% filter(dist_km <= cutoff_km), by = c("lat", "lon")) %>%
      transmute(SampleID, site, site_source = "nearest site", dist_km = round(dist_km, 3))
  }
  todo <- todo %>% filter(!SampleID %in% by_nearest$SampleID)

  # 4. Greedy clustering of what is left. Only eligible samples (public, or the overridden batch) may
  #    anchor a site; each round the anchor location with the most unassigned samples within the cutoff
  #    (ties: lowest mean distance, then lowest sample number) becomes a new site at its own coordinates.
  clust_locs <- todo %>%
    group_by(lat, lon) %>%
    summarise(n = n(),
              eligible = any(anchor_ok),
              anchor_sample = if (any(anchor_ok)) SampleID[anchor_ok][order(sample_num[anchor_ok], SampleID[anchor_ok])][1] else NA_character_,
              .groups = "drop") %>%
    mutate(anchor_num = sample_num(anchor_sample))
  next_num <- suppressWarnings(max(as.numeric(str_extract(master$sites$glamr_sampling_site, "(?<=^glamr_)[0-9]+$")), na.rm = TRUE))
  if (!is.finite(next_num)) next_num <- 0
  new_sites <- tibble(glamr_sampling_site = character(), lat = numeric(), lon = numeric(),
                      anchor_sample = character(), n_samples = integer())
  loc_site <- rep(NA_character_, nrow(clust_locs))
  if (nrow(clust_locs)) {
    d <- haversine_km(clust_locs$lon, clust_locs$lat, clust_locs$lon, clust_locs$lat)
    near <- d <= cutoff_km
    active <- rep(TRUE, nrow(clust_locs))
    repeat {
      cand <- which(clust_locs$eligible & active)
      if (!length(cand)) break
      nb <- near[cand, , drop = FALSE] & matrix(active, nrow = length(cand), ncol = length(active), byrow = TRUE)
      w <- matrix(clust_locs$n, nrow = length(cand), ncol = length(active), byrow = TRUE)
      n_close <- rowSums(nb * w)
      mean_d <- rowSums(d[cand, , drop = FALSE] * nb * w) / n_close
      pick <- cand[order(-n_close, mean_d, clust_locs$anchor_num[cand], clust_locs$anchor_sample[cand])[1]]
      members <- which(active & near[pick, ])
      next_num <- next_num + 1
      name <- str_glue("glamr_{next_num}")
      loc_site[members] <- name
      active[members] <- FALSE
      new_sites <- add_row(new_sites, glamr_sampling_site = name, lat = clust_locs$lat[pick], lon = clust_locs$lon[pick],
                           anchor_sample = clust_locs$anchor_sample[pick], n_samples = as.integer(sum(clust_locs$n[members])))
    }
  }
  by_cluster <- todo %>%
    inner_join(clust_locs %>% mutate(site = loc_site) %>% select(lat, lon, site), by = c("lat", "lon")) %>%
    mutate(site_source = if_else(is.na(site), "unassignable (no site or eligible anchor within cutoff)", "new cluster")) %>%
    select(SampleID, site, site_source)

  assigned <- bind_rows(existing, by_noaa, by_nearest, by_cluster)
  result <- master$samples %>%
    select(SampleID, StudyID, sample_type, is_control, is_private, lat, lon, NOAA_Site) %>%
    left_join(assigned, by = "SampleID") %>%
    mutate(site_source = case_when(!is.na(site_source) ~ site_source,
                                   is_control ~ "control (not assigned)",
                                   TRUE ~ "no coordinates"))
  list(assignments = result, new_sites = new_sites)
}

write_site_outputs <- function(master, sa, batch) {
  new_assign <- sa$assignments %>%
    filter(site_source %in% c("NOAA_Site", "nearest site", "new cluster"))
  new_assign <- if (!is.null(batch)) {
    new_assign %>% filter(SampleID %in% batch$SampleID)
  } else {
    new_assign %>% filter(sample_type == "metagenome")
  }
  # Sites are only proposed if something being assigned now actually uses them; others are re-derived
  # identically on later runs.
  used_new_sites <- sa$new_sites %>% filter(glamr_sampling_site %in% new_assign$site)
  if (nrow(used_new_sites) < nrow(sa$new_sites)) {
    # Keep numbering contiguous in what gets pasted: renumber the used sites in creation order
    first_num <- min(as.numeric(str_extract(sa$new_sites$glamr_sampling_site, "[0-9]+$")))
    renumber <- setNames(str_glue("glamr_{first_num + seq_len(nrow(used_new_sites)) - 1}"), used_new_sites$glamr_sampling_site)
    used_new_sites$glamr_sampling_site <- unname(renumber[used_new_sites$glamr_sampling_site])
    new_assign$site <- if_else(new_assign$site %in% names(renumber), unname(renumber[new_assign$site]), new_assign$site)
    sa$assignments <- sa$assignments %>%
      mutate(unproposed = site %in% setdiff(sa$new_sites$glamr_sampling_site, names(renumber)),
             site_source = if_else(unproposed, "new cluster (not needed for this run; not proposed)", site_source),
             site = case_when(site %in% names(renumber) ~ unname(renumber[site]),
                              unproposed ~ NA_character_,
                              TRUE ~ site)) %>%
      select(-unproposed)
  }

  write_out(used_new_sites %>%
              transmute(glamr_sampling_site, lat, lon, method = "clustering",
                        seagull_platform = NA, seagull_staging_platform = NA),
            "new_sampling_sites.tsv")
  write_out(used_new_sites, "new_sampling_sites_details.tsv")
  write_out(new_assign %>% transmute(SampleID, StudyID, clustered_site = site), "new_site_assignments.tsv")
  write_out(sa$assignments, "site_assignment_report.tsv")

  site_tbl <- bind_rows(master$sites %>% select(glamr_sampling_site, lat, lon, platform = all_of(api$platform_col)),
                        used_new_sites %>% select(glamr_sampling_site, lat, lon) %>% mutate(platform = NA_real_))
  needs_platform <- new_assign %>%
    count(site, name = "n_samples") %>%
    inner_join(site_tbl, by = c("site" = "glamr_sampling_site")) %>%
    filter(is.na(platform)) %>%
    select(glamr_sampling_site = site, lat, lon, n_samples)
  write_out(needs_platform, "platform_requests.tsv")

  msg("Site assignment summary:")
  sa$assignments %>%
    filter(if (!is.null(batch)) SampleID %in% batch$SampleID else sample_type == "metagenome") %>%
    count(site_source) %>% { walk2(.$site_source, .$n, ~ msg("  {.x}: {.y}")) }
  msg("  new sites to add to `sampling_sites`: {nrow(used_new_sites)}; sites needing a GLOS {env_name} platform: {nrow(needs_platform)}")
  sa
}

# ---- Seagull API -------------------------------------------------------------------------------
api_get_json <- function(path) {
  r <- httr::RETRY("GET", paste0(api$base, path), httr::timeout(120), times = 3, quiet = TRUE)
  httr::stop_for_status(r, task = str_glue("GET {api$base}{path} (Seagull {env_name} API)"))
  jsonlite::fromJSON(httr::content(r, "text", encoding = "UTF-8"), simplifyVector = FALSE)
}

loaded_on_platforms <- function(platform_ids) {
  map_dfr(unique(na.omit(platform_ids)), function(pid) {
    ds <- api_get_json(str_glue("/obs-datasets?platformId={pid}"))
    tibble(platform_id = pid,
           obs_dataset_id = map_int(ds, ~ as.integer(.x$obs_dataset_id %||% NA)),
           org_platform_id = map_chr(ds, ~ .x$org_platform_id %||% NA_character_),
           created_at = map_chr(ds, ~ .x$created_at %||% NA_character_))
  }) %>%
    mutate(SampleID = str_match(org_platform_id, ORG_ID_REGEX)[, 2])
}

read_ledger <- function() {
  if (!file.exists(ledger_path)) return(tibble(SampleID = character(), env = character(), status = character()))
  read_tsv(ledger_path, col_types = cols(.default = "c"))
}

append_ledger <- function(row) {
  write_tsv(row, ledger_path, append = file.exists(ledger_path), na = "")
}

# Parameter config: which yaml keys exist, their standard names, canonical units, and which standard
# names each platform accepts.
load_parameter_config <- function() {
  yaml_map <- yaml::read_yaml("config/seagull/parameter_mapping.yaml") %>% unlist()
  param_tbl <- read_tsv("config/seagull/parameters.tsv", col_types = cols(.default = "c")) %>%
    mutate(multiplier = as.numeric(multiplier), offset = as.numeric(offset))
  taxa <- read_tsv("config/seagull/taxa.tsv", col_types = cols(.default = "c"))
  toxins <- read_tsv("config/seagull/toxin_genes.tsv", col_types = cols(.default = "c"))

  configs <- api_get_json("/parameter-configurations")
  canonical <- tibble(standard_name = map_chr(configs, ~ .x$standard_name %||% NA_character_),
                      api_canonical_unit = map_chr(configs, ~ as.character(.x$canonical_unit_id %||% NA_character_)))

  expected <- bind_rows(
    param_tbl %>% select(seagull_parameter, canonical_unit),
    tibble(seagull_parameter = c("depth_min", "depth_max"), canonical_unit = "meters"),
    tibble(seagull_parameter = "sample_collection_number", canonical_unit = "1"),
    taxa %>% transmute(seagull_parameter, canonical_unit = "percent"),
    toxins %>% transmute(seagull_parameter, canonical_unit = "TPM")
  ) %>%
    mutate(standard_name = unname(yaml_map[seagull_parameter])) %>%
    left_join(canonical, by = "standard_name")

  unit_mismatch <- expected %>% filter(!is.na(api_canonical_unit), canonical_unit != api_canonical_unit)
  if (nrow(unit_mismatch)) {
    print(as.data.frame(unit_mismatch))
    stop("Canonical units in config/seagull/parameters.tsv no longer match Seagull /parameter-configurations. Fix the conversions before pushing.")
  }
  list(yaml_map = yaml_map, param_tbl = param_tbl, taxa = taxa, toxins = toxins, expected = expected)
}

platform_parameters <- function(platform_ids) {
  params <- api_get_json("/parameters")
  tibble(platform_id = map_dbl(params, ~ as.numeric(.x$platform_id %||% NA)),
         standard_name = map_chr(params, ~ .x$parameter_name %||% NA_character_)) %>%
    filter(platform_id %in% platform_ids)
}

# ---- GLAMR data from Postgres ------------------------------------------------------------------
pg_connect <- function() {
  pw <- Sys.getenv("PGPASSWORD", unset = "")
  if (pw == "") pw <- read_secret(".secrets/glamr_pg_password")
  dbConnect(RPostgres::Postgres(), dbname = "glamr_data", host = "cayman.earth.lsa.umich.edu",
            port = 5432, user = "glamr_admin", password = pw)
}

sql_in <- function(con, x) paste(dbQuoteString(con, unique(x)), collapse = ", ")

samples_present <- function(con, table, id_col, ids) {
  if (!length(ids)) return(character())
  q <- str_glue('SELECT s FROM unnest(ARRAY[{sql_in(con, ids)}]::text[]) AS s
                 WHERE EXISTS (SELECT 1 FROM "{table}" t WHERE t."{id_col}" = s)')
  dbGetQuery(con, q)$s
}

get_taxa_abundance <- function(con, ids, taxa) {
  if (!length(ids)) return(tibble(SampleID = character(), parameter = character(), value = numeric()))
  map_dfr(split(taxa, taxa$rank), function(tx) {
    col <- str_to_title(tx$rank[1]) # "Genus" / "Class"
    dbGetQuery(con, str_glue('SELECT "SampleID", "{col}" AS tax_name, SUM(percent_abundance) AS value
                              FROM "read_mapping_LCA_summary"
                              WHERE "SampleID" IN ({sql_in(con, ids)}) AND "{col}" IN ({sql_in(con, tx$tax_name)})
                              GROUP BY 1, 2')) %>%
      inner_join(tx, by = "tax_name")
  }) %>%
    transmute(SampleID, parameter = seagull_parameter, value = as.numeric(value))
}

get_toxin_tpm <- function(con, ids, toxins) {
  if (!length(ids)) return(tibble(SampleID = character(), parameter = character(), value = numeric()))
  u100 <- dbGetQuery(con, str_glue("SELECT DISTINCT uniref100_id, uniref90_id FROM uniref100_info
                                    WHERE uniref90_id IN ({sql_in(con, toxins$uniref90_id)})"))
  dbGetQuery(con, str_glue("SELECT sample AS \"SampleID\", uniref100_id, tpm FROM tpm
                            WHERE uniref100_id IN ({sql_in(con, u100$uniref100_id)})
                              AND sample IN ({sql_in(con, ids)})")) %>%
    inner_join(u100, by = "uniref100_id", relationship = "many-to-many") %>%
    group_by(SampleID, uniref90_id) %>%
    summarise(value = sum(tpm), .groups = "drop") %>%
    inner_join(toxins, by = "uniref90_id") %>%
    transmute(SampleID, parameter = seagull_parameter, value)
}

# ---- Records -----------------------------------------------------------------------------------
# Environmental metadata, converted to Seagull canonical units, in long format.
metadata_params <- function(samples, param_tbl) {
  cols <- intersect(param_tbl$glamr_column, names(samples))
  long <- samples %>%
    select(SampleID, all_of(cols)) %>%
    mutate(across(all_of(cols), na_if_missing)) %>%
    pivot_longer(-SampleID, names_to = "glamr_column", values_to = "raw", values_drop_na = TRUE)

  depth_ranges <- long %>%
    filter(glamr_column == "depth", str_detect(raw, "^\\s*[0-9.]+\\s*-\\s*[0-9.]+\\s*$")) %>%
    separate_wider_delim(raw, "-", names = c("depth_min", "depth_max")) %>%
    pivot_longer(c(depth_min, depth_max), names_to = "parameter", values_to = "raw") %>%
    transmute(SampleID, parameter, value = as.numeric(str_trim(raw)), raw)

  converted <- long %>%
    anti_join(depth_ranges %>% distinct(SampleID) %>% mutate(glamr_column = "depth"), by = c("SampleID", "glamr_column")) %>%
    inner_join(param_tbl, by = "glamr_column") %>%
    mutate(num = suppressWarnings(as.numeric(raw)),
           value = num * multiplier + offset) %>%
    transmute(SampleID, parameter = seagull_parameter, value, raw)

  bind_rows(converted, depth_ranges)
}

# Samples that share a location and collection time are offset by whole seconds (in sample-number
# order) so each gets a distinct timestamp on the platform. Computed over all GLAMR metagenomes so
# the offsets do not depend on which batch is being pushed.
replicate_timestamps <- function(samples) {
  samples %>%
    filter(sample_type == "metagenome", !is_control, !is.na(lat), !is.na(lon), !is.na(timestamp)) %>%
    mutate(ts_min = lubridate::floor_date(timestamp, "minute")) %>%
    group_by(lat, lon, ts_min) %>%
    arrange(sample_num, SampleID, .by_group = TRUE) %>%
    mutate(replicate_num = row_number(),
           seagull_timestamp = ts_min + lubridate::seconds(replicate_num - 1)) %>%
    ungroup() %>%
    select(SampleID, replicate_num, seagull_timestamp)
}

# ---- Commands ----------------------------------------------------------------------------------
cmd_status <- function(master) {
  platforms <- master$sites[[api$platform_col]]
  loaded <- loaded_on_platforms(platforms)
  glamr <- loaded %>% filter(!is.na(SampleID)) %>%
    left_join(master$sites %>% select(glamr_sampling_site, platform_id = all_of(api$platform_col)), by = "platform_id")
  dups <- glamr %>% group_by(SampleID) %>% filter(n() > 1) %>% arrange(SampleID, created_at) %>% ungroup()
  write_out(glamr, str_glue("seagull_loaded_{env_name}.tsv"))
  write_out(dups, str_glue("seagull_duplicates_{env_name}.tsv"))
  msg("{env_name}: {n_distinct(glamr$SampleID)} GLAMR samples in {nrow(glamr)} datasets on {n_distinct(glamr$platform_id)} platforms; {n_distinct(dups$SampleID)} samples with duplicate datasets")
  other <- loaded %>% filter(is.na(SampleID))
  if (nrow(other)) msg("  ({nrow(other)} non-GLAMR datasets on these platforms were ignored)")
}

cmd_assign_sites <- function(master) {
  batch <- resolve_batch(master$samples)
  sa <- assign_sites(master, batch_ids = batch$SampleID %||% character(), allow_private = isTRUE(args$allow_private))
  invisible(write_site_outputs(master, sa, batch))
}

cmd_push <- function(master) {
  batch <- resolve_batch(master$samples)
  allow_private <- isTRUE(args$allow_private)
  sa <- assign_sites(master, batch_ids = batch$SampleID, allow_private = allow_private)
  sa <- write_site_outputs(master, sa, batch)
  pc <- load_parameter_config()

  site_platforms <- master$sites %>% select(site = glamr_sampling_site, platform_id = all_of(api$platform_col), site_lat = lat, site_lon = lon)
  report <- batch %>%
    select(SampleID, StudyID, is_private, private, lat, lon, timestamp, sample_num) %>%
    left_join(sa$assignments %>% select(SampleID, site, site_source), by = "SampleID") %>%
    left_join(site_platforms, by = "site")

  # Already in Seagull? (public API listing + our own ledger, since the API listing can lag behind)
  loaded <- loaded_on_platforms(master$sites[[api$platform_col]])
  ledger <- read_ledger() %>% filter(env == env_name)
  ledger_ok <- ledger %>% filter(status %in% c("success", "success (confirmed after error)")) %>% pull(SampleID)
  ledger_unconfirmed <- setdiff(ledger %>% filter(status == "unconfirmed") %>% pull(SampleID), loaded$SampleID)
  report <- report %>%
    left_join(loaded %>% filter(!is.na(SampleID)) %>% group_by(SampleID) %>%
                summarise(seagull_datasets = paste(org_platform_id, collapse = "; "), .groups = "drop"),
              by = "SampleID")

  # GLAMR data availability
  con <- pg_connect()
  on.exit(dbDisconnect(con), add = TRUE)
  ids <- batch$SampleID
  msg("Checking Postgres for read_mapping_LCA_summary and tpm data for {length(ids)} samples")
  has_lca <- samples_present(con, "read_mapping_LCA_summary", "SampleID", ids)
  has_tpm <- samples_present(con, "tpm", "sample", ids)
  with_data <- intersect(has_lca, has_tpm)
  msg("Pulling taxa abundances and toxin gene TPMs for {length(with_data)} samples")
  taxa_abund <- get_taxa_abundance(con, with_data, pc$taxa)
  toxin_tpm <- get_toxin_tpm(con, with_data, pc$toxins)

  # Build long-format records for every sample with data (also for blocked ones, so the dry run
  # shows what would be sent)
  meta <- metadata_params(master$samples %>% filter(SampleID %in% with_data), pc$param_tbl)
  bad_values <- meta %>% filter(is.na(value)) %>% group_by(SampleID) %>%
    summarise(unparseable_values = paste0(parameter, "=", raw, collapse = "; "), .groups = "drop")
  records <- bind_rows(
    meta %>% filter(!is.na(value)) %>% select(SampleID, parameter, value),
    tibble(SampleID = with_data, parameter = "sample_collection_number", value = sample_num(with_data)),
    taxa_abund %>% arrange(SampleID, desc(value)),
    toxin_tpm
  )

  # Parameters must be in GLOS's YAML mapping and configured on the target platform
  plat_params <- platform_parameters(unique(na.omit(report$platform_id)))
  records <- records %>%
    left_join(report %>% select(SampleID, platform_id), by = "SampleID") %>%
    mutate(standard_name = unname(pc$yaml_map[parameter])) %>%
    left_join(plat_params %>% mutate(on_platform = TRUE), by = c("platform_id", "standard_name")) %>%
    mutate(keep = !is.na(standard_name) & coalesce(on_platform, FALSE),
           drop_reason = case_when(is.na(standard_name) ~ "not in GLOS YAML",
                                   is.na(platform_id) ~ NA_character_, # no platform yet; reported as a blocker instead
                                   !keep ~ "not configured on platform"))
  dropped <- records %>% filter(!keep, !is.na(drop_reason)) %>% group_by(SampleID) %>%
    summarise(dropped_params = paste0(sort(unique(str_glue("{parameter} ({drop_reason})"))), collapse = "; "), .groups = "drop")
  records <- records %>% filter(keep) %>% select(SampleID, parameter, value)

  ts <- replicate_timestamps(master$samples)
  n_params <- records %>% count(SampleID, name = "n_params")
  n_omics <- records %>% filter(str_detect(parameter, "_abundance$")) %>% count(SampleID, name = "n_omics_params")

  report <- report %>%
    left_join(ts, by = "SampleID") %>%
    left_join(n_params, by = "SampleID") %>%
    left_join(n_omics, by = "SampleID") %>%
    left_join(dropped, by = "SampleID") %>%
    left_join(bad_values, by = "SampleID") %>%
    mutate(has_lca = SampleID %in% has_lca,
           has_tpm = SampleID %in% has_tpm,
           already_loaded = SampleID %in% loaded$SampleID | SampleID %in% ledger_ok,
           unconfirmed_push = SampleID %in% ledger_unconfirmed,
           blocked_by = pmap_chr(list(is_private, site, site_source, platform_id, lat, lon, timestamp,
                                      has_lca, has_tpm, n_omics_params, already_loaded, unconfirmed_push),
                                 function(is_private, site, site_source, platform_id, lat, lon, timestamp,
                                          has_lca, has_tpm, n_omics_params, already_loaded, unconfirmed_push) {
             r <- c(
               if (already_loaded) "already loaded",
               if (unconfirmed_push && !isTRUE(args$retry_unconfirmed)) "earlier push unconfirmed (check Seagull, or use --retry-unconfirmed)",
               if (is_private && !allow_private) "private study",
               if (is.na(lat) || is.na(lon)) "no coordinates",
               if (is.na(timestamp)) "no parseable collection date",
               if (is.na(site) && site_source != "no coordinates") site_source,
               if (!is.na(site) && site_source != "existing assignment") "site assignment not yet in master (paste new_site_assignments.tsv)",
               if (!is.na(site) && is.na(platform_id)) str_glue("site {site} has no {env_name} platform"),
               if (!has_lca) "no read_mapping_LCA_summary data",
               if (!has_tpm) "no tpm data",
               if (has_lca && has_tpm && !is.na(platform_id) && coalesce(n_omics_params, 0L) == 0) "no omics parameters accepted by platform"
             )
             paste(r, collapse = "; ")
           }),
           ready = blocked_by == "")

  # Write records (one CSV per sample, as sent to Seagull)
  rec_dir <- file.path(run_dir, "records")
  dir.create(rec_dir, showWarnings = FALSE)
  record_csv <- function(id) {
    t <- report$seagull_timestamp[report$SampleID == id]
    records %>% filter(SampleID == id) %>%
      transmute(timestamp = format(t, "%Y-%m-%dT%H:%M:%SZ", tz = "UTC"), parameter, value = signif(value, 10))
  }
  built <- report %>% filter(!is.na(n_params), !is.na(seagull_timestamp)) %>% pull(SampleID)
  walk(built, ~ write_csv(record_csv(.x), file.path(rec_dir, str_glue("{.x}.csv")), na = ""))
  msg("  wrote {length(built)} record CSVs to {rec_dir}")

  write_out(report %>% select(SampleID, StudyID, ready, blocked_by, everything()) %>%
              mutate(timestamp = format(timestamp, "%Y-%m-%dT%H:%M:%SZ", tz = "UTC"),
                     seagull_timestamp = format(seagull_timestamp, "%Y-%m-%dT%H:%M:%SZ", tz = "UTC")),
            "push_report.tsv")

  msg("Pre-flight summary ({nrow(report)} samples): {sum(report$ready)} ready")
  report %>% filter(!ready) %>%
    separate_longer_delim(blocked_by, "; ") %>%
    count(blocked_by, sort = TRUE) %>% { walk2(.$blocked_by, .$n, ~ msg("  blocked: {.x} ({.y})")) }
  if (any(!is.na(report$dropped_params))) {
    report %>% filter(!is.na(dropped_params)) %>% separate_longer_delim(dropped_params, "; ") %>%
      count(dropped_params, sort = TRUE) %>% { walk2(.$dropped_params, .$n, ~ msg("  parameter dropped: {.x} ({.y} samples)")) }
  }

  if (!isTRUE(args$execute)) {
    msg("Dry run: nothing was sent to Seagull. Re-run with --execute to push the {sum(report$ready)} ready sample(s).")
    return(invisible(report))
  }

  # ---- POST ----
  key <- read_secret(api$key_file)
  to_push <- report %>% filter(ready)
  msg("Pushing {nrow(to_push)} sample(s) to Seagull {env_name}")
  for (i in seq_len(nrow(to_push))) {
    s <- to_push[i, ]
    upload_time <- format(as.numeric(Sys.time()), nsmall = 5)
    org_id <- str_glue("GLAMR.{s$SampleID}__{upload_time}")
    csv_text <- str_remove(format_csv(record_csv(s$SampleID), na = ""), "\n$")
    body <- list(
      platform_id = s$platform_id,
      org_platform_id = org_id,
      platform_name = str_glue("GLAMR sample {s$SampleID} collected {format(s$timestamp, '%Y-%m-%d %H:%M:%S', tz = 'UTC')} at {s$site} ul_{upload_time}"),
      obs_dataset_type = "deployment_site",
      public = TRUE,
      ndbc_sharing = FALSE,
      ncei_archiving = FALSE,
      attributes = list(
        list(attribute_name = "title", attribute_value = ""),
        list(attribute_name = "summary", attribute_value = ""),
        list(attribute_name = "infoUrl", attribute_value = "https://greatlakesomics.org/"),
        list(attribute_name = "creator_name", attribute_value = "Anders Kiledal"),
        list(attribute_name = "creator_email", attribute_value = "kiledal@umich.edu")
      ),
      deployment_site = list(latitude = s$lat, longitude = s$lon),
      init_data = csv_text
    )
    res <- tryCatch({
      r <- httr::POST(paste0(api$base, "/obs-datasets"),
                      httr::add_headers("X-API-Key" = key), httr::content_type_json(),
                      body = jsonlite::toJSON(body, auto_unbox = TRUE, digits = NA), httr::timeout(300))
      list(code = httr::status_code(r), text = httr::content(r, "text", encoding = "UTF-8"))
    }, error = function(e) list(code = NA_integer_, text = conditionMessage(e)))

    obs_id <- NA_character_
    if (identical(res$code, 201L)) {
      status <- "success"
      obs_id <- tryCatch(as.character(jsonlite::fromJSON(res$text)$obs_dataset_id), error = function(e) NA_character_)
    } else if (is.na(res$code) || res$code %in% c(408L, 429L, 500L, 502L, 503L, 504L)) {
      # Ambiguous: the dataset may have been created anyway (seen with 504s in 2024). Never re-POST
      # blindly; check whether it landed and otherwise leave it for a later run to confirm.
      msg("  {s$SampleID}: {res$code %|% 'no response'}; checking whether it landed")
      Sys.sleep(60)
      landed <- loaded_on_platforms(s$platform_id) %>% filter(org_platform_id == org_id)
      status <- if (nrow(landed)) "success (confirmed after error)" else "unconfirmed"
      if (nrow(landed)) obs_id <- as.character(landed$obs_dataset_id[1])
    } else {
      status <- "failed"
    }
    msg("  [{i}/{nrow(to_push)}] {s$SampleID} -> platform {s$platform_id} ({s$site}): {status} [{res$code}]")
    append_ledger(tibble(time = format(Sys.time(), "%Y-%m-%dT%H:%M:%S%z"), env = env_name, SampleID = s$SampleID,
                         StudyID = s$StudyID, site = s$site, platform_id = as.character(s$platform_id),
                         org_platform_id = org_id, http_status = as.character(res$code), status = status,
                         obs_dataset_id = obs_id, response = str_trunc(str_squish(res$text), 500)))
  }
  msg("Done. Ledger: {ledger_path}")
}

# ---- Main --------------------------------------------------------------------------------------
`%|%` <- function(a, b) if (is.na(a)) b else a
master <- load_master()
switch(command,
       "status" = cmd_status(master),
       "assign-sites" = cmd_assign_sites(master),
       "push" = cmd_push(master))
