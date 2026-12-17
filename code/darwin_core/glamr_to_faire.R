#!/usr/bin/env Rscript
"Export a GLAMR amplicon project as FAIRe (FAIR eDNA) tables plus edna2obis run configs, for building
Darwin Core Archives for GBIF and OBIS (see code/darwin_core/README.md).

Reads only files: DADA2 outputs under data/projects/{project}/dada2.*/ and a snapshot of the master sample
sheet (downloaded from Google Drive unless --sheet is given). Nothing is written to Drive or Postgres.

Usage:
  glamr_to_faire.R --project SET [options]
  glamr_to_faire.R (-h | --help)

Options:
  --project SET          GLAMR project (StudyID / data/projects/ directory, e.g. set_129).
  --targets SPECS        Comma-separated DADA2 target specs to include (e.g. 12S_rRNA_mito.245-431);
                         default: every dada2.* run in the project (except *_OLD / *_ERROR).
  --outdir DIR           Output directory (default: data/darwin_core/{project}_{YYYYMMDD})
  --sheet FILE           Local copy of Great_Lakes_Omics_Datasets.xlsx. Default: download a fresh snapshot from
                         Drive into {outdir}/source/ (kept with the export as provenance).
  --mapping FILE         Column mapping table, used when the sheet's metadata_units_and_notes tab has no
                         ciglr_fair_e / dwc_target values yet (default: config/darwin_core/metadata_mapping_draft.tsv)
  --dataset-config FILE  Dataset-level metadata (EML) YAML in edna2obis EML_config format
                         (default: config/darwin_core/datasets/{project}.yaml, else datasets/_template.yaml)
  --organelle MODE       16S plastid/mitochondria ASVs: 'host' uses the PR2 host (eukaryote) lineage when the
                         pipeline produced one, 'silva' keeps the SILVA Chloroplast/Mitochondria lineage
                         [default: host]
  --include-controls     Keep negative/positive control samples in the occurrence output (excluded by default).
  --allow-incomplete     Allow projects without data/projects/{project}/amplicon_pipeline_done.
  --glamr-dir DIR        GLAMR root [default: /nfs/turbo/lsa-kiledal/GLAMR]
  -h --help              Show this help.

Outputs (in --outdir):
  faire/projectMetadata.tsv, faire/sampleMetadata.tsv, faire/experimentRunMetadata.tsv   FAIRe metadata
  asv/{assay}_taxonomy.tsv, asv/{assay}_abundance.tsv   ASV tables in edna2obis (Tourmaline) layout
  emof_fields.tsv           eMoF template (one row per measurement, from the mapping)
  eml_config.yaml           dataset metadata for EML (copied from --dataset-config, with sheet-derived defaults)
  edna2obis_config_GBIF.yaml, edna2obis_config_WoRMS.yaml   run configs for code/darwin_core/run_edna2obis.sh
  export_summary.tsv, export_warnings.txt, README.md

Example:
  singularity exec -B /nfs/turbo ~/r_microbiome/r_microbiome.sif \\
    Rscript code/darwin_core/glamr_to_faire.R --project set_129
" -> doc

suppressPackageStartupMessages({
  library(tidyverse)
  library(glue)
})
options(warn = 1, readr.show_progress = FALSE)
opt <- docopt::docopt(doc)

glamr_dir <- normalizePath(opt$glamr_dir)
source(file.path(glamr_dir, "code/lib/glamr_sheet.R"))
source(file.path(glamr_dir, "code/lib/amplicon_taxonomy_clean.R"))

project <- opt$project
today <- format(Sys.Date(), "%Y%m%d")
outdir <- opt$outdir %||% file.path(glamr_dir, "data/darwin_core", glue("{project}_{today}"))
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
outdir <- normalizePath(outdir)
for (d in c("faire", "asv", "source")) dir.create(file.path(outdir, d), showWarnings = FALSE)
proj_dir <- file.path(glamr_dir, "data/projects", project)
conf_dir <- file.path(glamr_dir, "config/darwin_core")

warnings_log <- character()
# x unless it is NULL, empty, NA or "" (scalar helper for optional metadata)
`%or%` <- function(x, y) if (is.null(x) || !length(x) || is.na(x[1]) || identical(x[1], "")) y else x
target_spec_human <- function(spec) spec
msg <- function(...) message(glue(..., .envir = parent.frame()))
warn <- function(...) {
  w <- glue(..., .envir = parent.frame())
  warnings_log <<- c(warnings_log, w)
  message("WARNING: ", w)
}

if (!dir.exists(proj_dir)) stop(glue("No project directory {proj_dir}"))
if (!file.exists(file.path(proj_dir, "amplicon_pipeline_done")) && !opt$allow_incomplete) {
  stop(glue("{proj_dir}/amplicon_pipeline_done not found; the amplicon pipeline has not finished for {project}. ",
            "Use --allow-incomplete to export anyway."))
}

glamr_conf <- yaml::read_yaml(file.path(glamr_dir, "config/default.conf"))

# ----------------------------------------------------------------------------------------------------------------
# Master sheet (read-only snapshot)
# ----------------------------------------------------------------------------------------------------------------
xlsx <- if (!is.null(opt$sheet)) {
  snap <- file.path(outdir, "source", "Great_Lakes_Omics_Datasets.xlsx")
  if (!file.exists(opt$sheet)) stop(glue("--sheet {opt$sheet} not found"))
  # never copy a file onto itself (file.copy truncates it), e.g. when re-running from an export's own snapshot
  if (!file.exists(snap) || normalizePath(opt$sheet) != normalizePath(snap)) file.copy(opt$sheet, snap, overwrite = TRUE)
  opt$sheet
} else {
  msg("Downloading the master sheet from Drive")
  download_glamr_sheet(file.path(outdir, "source"))
}
sheet <- read_glamr_sheet(xlsx)

# ----------------------------------------------------------------------------------------------------------------
# Column mapping (sheet metadata_units_and_notes first, draft TSV as fallback)
# ----------------------------------------------------------------------------------------------------------------
map_cols <- c("ciglr_fair_e", "darwin_core_term", "dwc_target", "emof_type_id", "emof_unit_id")
units_tab <- sheet$units %>% mutate(across(everything(), clean_chr))
sheet_has_mapping <- all(c("ciglr_fair_e", "dwc_target") %in% names(units_tab)) &&
  any(!is.na(units_tab$dwc_target))
mapping <- if (sheet_has_mapping) {
  msg("Using the column mapping from the sheet's metadata_units_and_notes tab")
  units_tab
} else {
  map_file <- opt$mapping %||% file.path(conf_dir, "metadata_mapping_draft.tsv")
  warn("metadata_units_and_notes has no dwc_target values yet; using the draft mapping {map_file}")
  read_tsv(map_file, col_types = cols(.default = "c")) %>%
    select(Column_name, any_of(map_cols)) %>%
    right_join(units_tab %>% select(-any_of(map_cols)), by = "Column_name")
}
for (cc in map_cols) if (!cc %in% names(mapping)) mapping[[cc]] <- NA_character_
mapping <- mapping %>%
  mutate(across(c(Units, display_name), ~ str_remove_all(.x %||% NA_character_, '"') %>% str_squish()),
         dwc_target = str_to_lower(dwc_target)) %>%
  distinct(Column_name, .keep_all = TRUE)

# ----------------------------------------------------------------------------------------------------------------
# DADA2 runs in the project
# ----------------------------------------------------------------------------------------------------------------
run_dirs <- Sys.glob(file.path(proj_dir, "dada2.*")) %>%
  keep(dir.exists) %>%
  discard(~ str_detect(basename(.x), "_(OLD|ERROR)$|\\.(OLD|ERROR)$"))
runs <- tibble(run_dir = run_dirs, target_spec = str_remove(basename(run_dirs), "^dada2\\.")) %>%
  mutate(model = str_remove(target_spec, "\\.[^.]*$"),
         complete = file.exists(file.path(run_dir, "asv_table.tsv")) & file.exists(file.path(run_dir, "taxonomy.tsv")) &
           file.exists(file.path(run_dir, "asvs.fasta")))
if (!is.null(opt$targets)) runs <- runs %>% filter(target_spec %in% str_split_1(opt$targets, ",") %>% str_trim())
for (s in runs$target_spec[!runs$complete]) warn("Skipping {s}: missing asv_table.tsv, taxonomy.tsv or asvs.fasta")
runs <- runs %>% filter(complete)
if (!nrow(runs)) stop("No complete DADA2 runs to export")
msg("Exporting {nrow(runs)} DADA2 run(s): {paste(runs$target_spec, collapse = ', ')}")

# ----------------------------------------------------------------------------------------------------------------
# Static per-model metadata
# ----------------------------------------------------------------------------------------------------------------
target_gene_of <- c(
  "16S_rRNA_bac" = "16S rRNA", "16S_rRNA_arc" = "16S rRNA", "18S_rRNA_euk" = "18S rRNA",
  "12S_rRNA_mito" = "12S rRNA", "16S_rRNA_mito" = "16S rRNA", "COI_mito" = "COI", "ITS_euk" = "ITS")
target_scope_of <- c(
  "16S_rRNA_bac" = "Prokaryotes (Bacteria and Archaea), plus plastids and mitochondria",
  "16S_rRNA_arc" = "Archaea", "18S_rRNA_euk" = "Eukaryotes", "12S_rRNA_mito" = "Vertebrates (mitochondrial 12S)",
  "16S_rRNA_mito" = "Metazoa (mitochondrial 16S)", "COI_mito" = "Eukaryotes (mitochondrial COI)", "ITS_euk" = "Fungi and other eukaryotes")
db_label <- function(path) {
  b <- basename(path %||% NA_character_)
  case_when(
    is.na(b) ~ NA_character_,
    str_detect(b, "silva_nr99_v(\\d+\\.?\\d*)") ~ str_replace(b, ".*silva_nr99_v([0-9.]+[0-9]).*", "SILVA SSU Ref NR99 v\\1 (DADA2 formatted)"),
    str_detect(b, "pr2_version_") ~ str_replace(b, ".*pr2_version_([0-9.]+[0-9]).*", "PR2 v\\1 (DADA2 formatted)"),
    str_detect(b, "MIDORI2") ~ str_replace(b, ".*MIDORI2_([A-Z]+)_NUC_(GB[0-9]+)_([A-Za-z0-9]+)_.*", "MIDORI2 \\1 \\2 \\3"),
    str_detect(b, "unite") ~ str_replace(b, ".*unite_general_release_.*_(\\d{2})\\.(\\d{2})\\.(\\d{4}).*", "UNITE general release \\3-\\2-\\1 (DADA2 formatted)"),
    TRUE ~ b)
}
vsearch_models <- names(glamr_conf$amplicon_taxonomy_vsearch %||% list())
classify_method_of <- function(model) {
  if (model %in% vsearch_models) {
    ids <- glamr_conf$amplicon_taxonomy_vsearch[[model]]$min_identity
    glue("vsearch global alignment; consensus (80%) of top hits; per-rank minimum identity {ids}")
  } else "DADA2 assignTaxonomy (RDP naive Bayesian classifier), minBoot 50"
}

primer_tab <- bind_rows(
  sheet$primers %>% transmute(primer_name, sequence = clean_chr(primer_sequence), citation = clean_chr(citation), src = 1),
  jsonlite::read_json(file.path(glamr_dir, "pypelib/amplicon/primers.json"), simplifyVector = TRUE) %>%
    as_tibble() %>% transmute(primer_name = name, sequence = clean_chr(sequence), citation = clean_chr(citation), src = 2)) %>%
  filter(!is.na(primer_name)) %>%
  arrange(primer_name, is.na(sequence), src) %>%
  distinct(primer_name, .keep_all = TRUE)
primer_info <- function(name) {
  p <- primer_tab %>% filter(primer_name == name)
  if (!nrow(p)) tibble(primer_name = name, sequence = NA_character_, citation = NA_character_) else p
}
doi_of <- function(x) str_extract(x %||% NA_character_, "10\\.\\d{4,9}/[^\\s;,]+")

# ----------------------------------------------------------------------------------------------------------------
# Sample tables
# ----------------------------------------------------------------------------------------------------------------
seqs <- sheet$sequencing %>% mutate(across(everything(), clean_chr))
bios <- sheet$samples %>% mutate(across(everything(), clean_chr))
target_info <- if (file.exists(file.path(proj_dir, "target_info.tsv"))) {
  read_tsv(file.path(proj_dir, "target_info.tsv"), col_types = cols(.default = "c"))
} else tibble(sample = character(), layout = character(), fwd_primer = character(), rev_primer = character())

runinfo_of <- function(samp) {
  f <- file.path(glamr_dir, "data/omics/amplicons", samp, "reads/runinfo.json")
  if (!file.exists(f)) return(tibble(SeqSampleID = samp))
  r <- tryCatch(jsonlite::read_json(f, simplifyVector = TRUE), error = function(e) NULL)
  if (is.null(r) || !length(r)) return(tibble(SeqSampleID = samp))
  r <- as_tibble(r)
  tibble(SeqSampleID = samp,
         sra_run = paste(unique(na.omit(r$run %||% NA)), collapse = ","),
         instrument_model = mode_chr(r$model %||% NA_character_),
         platform = mode_chr(r$platform %||% NA_character_),
         sra_layout = mode_chr(r$library_layout %||% NA_character_),
         sra_sample_type = mode_chr(r$sample_type %||% NA_character_))
}

# ----------------------------------------------------------------------------------------------------------------
# Per-run processing
# ----------------------------------------------------------------------------------------------------------------
organelle_levels <- glamr_conf$amplicon_organelle_taxonomy %||% list()

process_run <- function(run_dir, target_spec, model) {
  msg("== {target_spec}")
  fa <- read_asv_fasta(file.path(run_dir, "asvs.fasta"))
  abund_wide <- read_tsv(file.path(run_dir, "asv_table.tsv"), col_types = cols(.default = "c"))
  names(abund_wide)[1] <- "lib_id"
  abund <- abund_wide %>%
    pivot_longer(-lib_id, names_to = "asv_key", values_to = "count") %>%
    mutate(count = as.numeric(count)) %>%
    filter(count > 0)
  # asv_table columns are tasvN (current) or sequences (older runs)
  seq_keyed_tab <- mean(str_detect(head(unique(abund$asv_key), 50), "^[ACGTN]{30,}$")) > 0.5
  abund <- if (seq_keyed_tab) {
    abund %>% mutate(sequence = toupper(asv_key)) %>% left_join(fa %>% select(asv_id, sequence, md5), by = "sequence")
  } else {
    abund %>% rename(asv_id = asv_key) %>% left_join(fa %>% select(asv_id, sequence, md5), by = "asv_id")
  }
  if (any(is.na(abund$md5))) {
    miss <- abund %>% filter(is.na(md5)) %>% distinct(asv_id, sequence)
    warn("{target_spec}: {nrow(miss)} ASVs in asv_table.tsv not found in asvs.fasta; computing MD5 from the table key")
    abund <- abund %>% mutate(sequence = coalesce(sequence, if (seq_keyed_tab) asv_key else NA_character_),
                              md5 = coalesce(md5, if_else(is.na(sequence), NA_character_, asv_md5(coalesce(sequence, "")))))
    abund <- abund %>% filter(!is.na(md5))
  }

  # taxonomy (+ organelle reclassification)
  ranks <- taxonomy_ranks_for_model(model, glamr_conf$amplicon_taxonomy_levels)
  key_join <- function(tax) {
    if (all(is.na(tax$asv_id))) tax %>% select(-asv_id) %>% mutate(sequence = toupper(sequence)) %>%
      inner_join(fa %>% select(asv_id, sequence, md5), by = "sequence")
    else tax %>% select(-sequence) %>% inner_join(fa %>% select(asv_id, sequence, md5), by = "asv_id")
  }
  tax <- read_dada2_taxonomy(file.path(run_dir, "taxonomy.tsv")) %>% key_join()
  ranks <- intersect(ranks, names(tax))
  # SILVA species calls (DADA2 addSpecies-style exact matching on short 16S fragments) are not reliable enough to
  # publish, so they are dropped here rather than with edna2obis's assays_to_skip_species_match, which removes the
  # last lineage element whatever its rank (i.e. drops the genus when there is no species call).
  species_unreliable <- model %in% c("16S_rRNA_bac", "16S_rRNA_arc")
  if (species_unreliable && "Species" %in% names(tax)) tax$Species <- NA_character_
  tax <- tax %>% select(asv_id, sequence, md5, all_of(ranks)) %>%
    clean_taxonomy(ranks = ranks) %>%
    mutate(tax_source = "main", tax_db = db_label(glamr_conf$amplicon_taxonomy_dbs[[model]]),
           classify_method = classify_method_of(model))
  # optional per-rank confidence (code/dada2_assign_taxonomy.R --boot-out; same layout as taxonomy.tsv)
  tax$Confidence <- NA_real_
  boot_f <- file.path(run_dir, c("taxonomy_boot.tsv", "taxonomy.seqs.boot.tsv")) %>% keep(file.exists) %>% head(1)
  if (length(boot_f)) {
    boot <- read_dada2_taxonomy(boot_f) %>% key_join()
    bm <- as.matrix(boot[match(tax$md5, boot$md5), intersect(ranks, names(boot))])
    ci <- match(tax$best_rank, colnames(bm))
    tax$Confidence <- suppressWarnings(as.numeric(bm[cbind(seq_len(nrow(tax)), ci)])) / 100
    msg("  per-rank bootstrap confidence from {basename(boot_f)}")
  }
  tax_ranks <- ranks
  if (opt$organelle == "host") {
    for (org in names(organelle_levels)) {
      f <- file.path(run_dir, glue("taxonomy_{org}.tsv"))
      if (!file.exists(f)) next
      o_ranks <- str_split_1(organelle_levels[[org]]$tax_levels, ",") %>% str_trim()
      otax <- read_dada2_taxonomy(f) %>% key_join()
      o_ranks <- intersect(o_ranks, names(otax))
      otax <- otax %>% select(asv_id, sequence, md5, all_of(o_ranks)) %>% clean_taxonomy(ranks = o_ranks) %>%
        filter(!is.na(best_name)) %>%
        mutate(tax_source = org, tax_db = db_label(organelle_levels[[org]]$db),
               classify_method = paste0("DADA2 assignTaxonomy against PR2 ", org, " 16S sequences labelled with host taxonomy, minBoot 50"))
      if (!nrow(otax)) next
      msg("  {nrow(otax)} {org} ASVs use the PR2 host lineage")
      tax <- tax %>% filter(!md5 %in% otax$md5) %>% bind_rows(otax)
      tax_ranks <- union(tax_ranks, o_ranks)
    }
  }

  # COI pseudogene screen (code/coi_asv_check.R)
  chk <- file.path(run_dir, "asv_coi_check.tsv")
  if (file.exists(chk)) {
    pc <- read_tsv(chk, col_types = cols(.default = "c"))
    if (all(c("asv_id", "likely_pseudogene") %in% names(pc))) {
      drop <- pc %>% filter(as.logical(likely_pseudogene)) %>% pull(asv_id)
      if (length(drop)) msg("  dropping {length(drop)} likely COI pseudogene ASVs")
      abund <- abund %>% filter(!asv_id %in% drop)
    }
  }

  # read tracking
  track <- if (file.exists(file.path(run_dir, "track_read_counts.tsv"))) {
    read_tsv(file.path(run_dir, "track_read_counts.tsv"), col_types = cols(.default = "c")) %>%
      rename(lib_id = 1) %>% select(lib_id, any_of(c("input", "nonchim")))
  } else tibble(lib_id = character())

  list(target_spec = target_spec, model = model, abund = abund, tax = tax, tax_ranks = tax_ranks, track = track)
}

run_data <- pmap(runs %>% select(run_dir, target_spec, model), process_run)
names(run_data) <- runs$target_spec

# ----------------------------------------------------------------------------------------------------------------
# Libraries (experimentRunMetadata) and samples (sampleMetadata)
# ----------------------------------------------------------------------------------------------------------------
libs <- map_dfr(run_data, function(r) {
  r$abund %>% group_by(lib_id) %>%
    summarise(output_read_count = sum(count), output_otu_num = n_distinct(md5), .groups = "drop") %>%
    left_join(r$track, by = "lib_id") %>%
    mutate(assay_name = r$target_spec, model = r$model)
})
unknown_libs <- setdiff(libs$lib_id, seqs$SeqSampleID)
if (length(unknown_libs)) warn("{length(unknown_libs)} libraries in ASV tables are not in the sheet's sequencing tab (dropped): {paste(head(unknown_libs, 5), collapse = ', ')}")
libs <- libs %>% filter(lib_id %in% seqs$SeqSampleID) %>%
  left_join(seqs %>% select(lib_id = SeqSampleID, samp_name = BioSampleID, sra_accession = `SRA accession`,
                            sheet_target = amplicon_target, F_primer, R_primer, sequencing_type, seq_exclude = exclude),
            by = "lib_id") %>%
  left_join(target_info %>% select(lib_id = sample, layout, det_fwd = fwd_primer, det_rev = rev_primer), by = "lib_id")
no_bios <- libs %>% filter(is.na(samp_name))
if (nrow(no_bios)) warn("{nrow(no_bios)} libraries have no BioSampleID in the sequencing tab (dropped)")
libs <- libs %>% filter(!is.na(samp_name))
libs <- libs %>% left_join(map_dfr(unique(libs$lib_id), runinfo_of) %>% rename(lib_id = SeqSampleID), by = "lib_id")
for (cc in c("sra_run", "instrument_model", "platform", "sra_layout", "sra_sample_type")) if (!cc %in% names(libs)) libs[[cc]] <- NA_character_
dup_libs <- libs %>% count(assay_name, samp_name) %>% filter(n > 1)
if (nrow(dup_libs)) warn("{nrow(dup_libs)} biosample x assay combinations have more than one library (kept as separate events)")

bios_sel <- bios %>% filter(SampleID %in% libs$samp_name)
num <- function(x) suppressWarnings(as.numeric(x))
is_true <- function(x) str_to_upper(x %||% NA_character_) %in% c("TRUE", "T", "1", "YES")

depth_split <- str_match(bios_sel$depth %||% NA_character_, "^\\s*(-?[0-9.]+)\\s*(?:-|to)\\s*([0-9.]+)\\s*$")
lake_of <- function(geo) {
  g <- str_remove(geo %||% NA_character_, "^[A-Za-z ]+:\\s*")
  if_else(str_detect(g %||% "", regex("\\b(Lake|River|Bay|Reservoir|Pond|Creek|Strait|Harbor|Harbour)\\b", ignore_case = TRUE)),
          g, NA_character_)
}

samp_meta <- bios_sel %>%
  transmute(
    samp_name = SampleID,
    samp_category = case_when(is_true(is_blank_neg_control) ~ "negative control",
                              is_true(is_mock_community_or_pos_control) ~ "positive control",
                              TRUE ~ "sample"),
    materialSampleID = SampleID,
    verbatimLabel = SampleName,
    decimalLatitude = num(lat), decimalLongitude = num(lon),
    verbatimSRS = if_else(!is.na(num(lat)), "EPSG:4326", NA_character_),
    geo_loc_name = geo_loc_name,
    waterBody = lake_of(geo_loc_name),
    eventDate = format_iso_datetime(collection_date),
    minimumDepthInMeters = coalesce(num(depth_split[, 2]), num(depth)),
    maximumDepthInMeters = coalesce(num(depth_split[, 3]), num(depth)),
    biosample_accession = Biosample,
    bioproject_accession = ProjectID)

# SRA sample_type is a second opinion on controls (e.g. set_129 marks negative controls there)
sra_ctrl <- libs %>% filter(str_detect(coalesce(sra_sample_type, ""), regex("control|blank", ignore_case = TRUE))) %>%
  distinct(samp_name, sra_sample_type)
mismatch <- samp_meta %>% filter(samp_name %in% sra_ctrl$samp_name, samp_category == "sample")
if (nrow(mismatch)) warn("{nrow(mismatch)} biosamples are controls according to SRA but not flagged is_blank_neg_control in the sheet: {paste(head(mismatch$samp_name, 5), collapse = ', ')}")

# mapped columns
constructed <- c("decimalLatitude", "decimalLongitude", "eventDate", "minimumDepthInMeters", "geo_loc_name",
                 "samp_category", "biosample_accession", "bioproject_accession")
map_use <- mapping %>%
  filter(dwc_target %in% c("sample", "emof"), !is.na(ciglr_fair_e), Column_name %in% names(bios_sel),
         !ciglr_fair_e %in% constructed)
unmapped <- bios_sel %>% select(where(~ any(!is.na(.x)))) %>% names() %>%
  setdiff(c(mapping$Column_name[!is.na(mapping$dwc_target)],
            "SampleID", "id_fixed", "sample_input_complete", "SampleName", "StudyID", "Notes", "keywords"))
if (length(unmapped)) warn("Sample columns with data but no mapping (not exported): {paste(unmapped, collapse = ', ')}")
# several GLAMR columns can map to the same FAIRe term (e.g. the site columns -> station_id): coalesce them
mapped <- list()
for (i in seq_len(nrow(map_use))) {
  m <- map_use[i, ]
  v <- bios_sel[[m$Column_name]]
  mapped[[m$ciglr_fair_e]] <- if (is.null(mapped[[m$ciglr_fair_e]])) v else coalesce(mapped[[m$ciglr_fair_e]], v)
  if (m$dwc_target == "emof" && !is.na(m$Units) && !str_detect(m$Units, regex("TRUE|FALSE", ignore_case = TRUE))) {
    u <- paste0(m$ciglr_fair_e, "_unit")
    mapped[[u]] <- coalesce(mapped[[u]] %||% rep(NA_character_, nrow(bios_sel)), if_else(is.na(v), NA_character_, m$Units))
  }
}
mapped <- as_tibble(mapped)
samp_meta <- bind_cols(samp_meta, mapped) %>%
  left_join(libs %>% group_by(samp_name) %>% summarise(assay_name = paste(sort(unique(assay_name)), collapse = " | ")),
            by = "samp_name") %>%
  select(where(~ any(!is.na(.x))), samp_name, samp_category) %>%
  relocate(samp_name, samp_category, materialSampleID)

no_coords <- samp_meta %>% filter(samp_category == "sample", is.na(decimalLatitude) | is.na(decimalLongitude))
if (nrow(no_coords)) warn("{nrow(no_coords)} non-control samples lack coordinates; GBIF/OBIS will reject or flag them: {paste(head(no_coords$samp_name, 5), collapse = ', ')}")
no_date <- samp_meta %>% filter(samp_category == "sample", is.na(eventDate))
if (nrow(no_date)) warn("{nrow(no_date)} non-control samples lack collection_date")

erm <- libs %>%
  transmute(samp_name, assay_name, lib_id,
            seq_run_id = NA_character_,
            associatedSequences = if_else(is.na(sra_run) | sra_run == "", NA_character_,
                                          paste0("https://www.ncbi.nlm.nih.gov/sra/", str_replace_all(sra_run, ",", " | https://www.ncbi.nlm.nih.gov/sra/"))),
            seq_samp_id = sra_accession,
            input_read_count = input, output_read_count, output_otu_num)

# ----------------------------------------------------------------------------------------------------------------
# ASV tables (edna2obis / Tourmaline layout)
# ----------------------------------------------------------------------------------------------------------------
assay_files <- imap(run_data, function(r, spec) {
  keep_libs <- erm$lib_id[erm$assay_name == spec]
  ab <- r$abund %>% filter(lib_id %in% keep_libs) %>%
    group_by(md5, lib_id) %>% summarise(count = sum(count), .groups = "drop")
  tx <- r$tax %>% filter(md5 %in% ab$md5) %>% distinct(md5, .keep_all = TRUE)
  rank_cols <- r$tax_ranks
  for (rc in rank_cols) if (!rc %in% names(tx)) tx[[rc]] <- NA_character_
  tax_out <- tx %>%
    transmute(seq_id = md5, dna_sequence = sequence,
              taxonomy = lineage_verbatim,
              # GBIF's backbone and WoRMS list Candidatus taxa without the prefix ("Planktophila"); the prefix is kept
              # in the raw lineage (taxonomy column) and in clean_taxon_names() output used for NCBI matching
              verbatimIdentification = str_remove_all(lineage_clean, "(?<=^|;)Candidatus "),
              across(all_of(rank_cols)),
              Confidence = if_else(is.na(Confidence), "", format(round(Confidence, 2), nsmall = 2)),
              classify_method = paste0(classify_method, "; ", tax_db,
                                       if_else(tax_source == "main", "", paste0("; ", tax_source, " host lineage"))))
  abund_out <- ab %>% pivot_wider(names_from = lib_id, values_from = count, values_fill = 0) %>%
    rename(seq_id = md5)
  tf <- file.path(outdir, "asv", glue("{spec}_taxonomy.tsv"))
  af <- file.path(outdir, "asv", glue("{spec}_abundance.tsv"))
  write_tsv(tax_out, tf, na = "")
  write_tsv(abund_out, af, na = "")
  list(taxonomy_file = tf, abundance_file = af, n_asv = nrow(tax_out), n_lib = ncol(abund_out) - 1,
       n_reads = sum(ab$count), unassigned = sum(tax_out$verbatimIdentification == ""),
       amplicon_len = median(nchar(tax_out$dna_sequence)))
})

# ----------------------------------------------------------------------------------------------------------------
# projectMetadata (GENERIC FAIRe: project_level column + one column per assay)
# ----------------------------------------------------------------------------------------------------------------
ds_conf_file <- opt$dataset_config %||% {
  f <- file.path(conf_dir, "datasets", glue("{project}.yaml"))
  if (file.exists(f)) f else file.path(conf_dir, "datasets", "_template.yaml")
}
if (str_detect(ds_conf_file, "_template")) warn("No dataset config at config/darwin_core/datasets/{project}.yaml; using the template (EML will be incomplete)")
ds_conf <- yaml::read_yaml(ds_conf_file)
faire_project <- ds_conf$faire_project %||% list()
eml <- ds_conf$eml_metadata %||% list()

study <- sheet$studies %>% filter(dataset == project) %>% mutate(across(everything(), clean_chr))
paper <- if (nrow(study) && !is.null(sheet$papers)) {
  sheet$papers %>% filter(PaperID %in% str_split_1(study$Primary_pub %or% "", ",\\s*")) %>% slice_head(n = 1)
} else NULL

project_id <- faire_project$project_id %or% glue("glamr-{project}")
project_level <- list(
  project_name = faire_project$project_name %or% eml$title %or% study$`Location and Sampling Scheme` %or% project,
  project_id = project_id,
  parent_project_id = faire_project$parent_project_id %or% "glamr",
  project_contact = faire_project$project_contact,
  recordedBy = faire_project$recordedBy,
  recordedByID = faire_project$recordedByID,
  institution = faire_project$institution %or% "University of Michigan",
  institutionID = faire_project$institutionID %or% "https://ror.org/00jmfr291",
  study_factor = faire_project$study_factor,
  assay_type = "metabarcoding",
  checkls_ver = "FAIRe_checklist_v1.0.2.xlsx",
  mod_date = format(Sys.Date()),
  license = faire_project$license %or% "http://creativecommons.org/licenses/by/4.0/legalcode",
  rightsHolder = faire_project$rightsHolder,
  accessRights = faire_project$accessRights,
  bibliographicCitation = faire_project$bibliographicCitation %or%
    (if (!is.null(paper) && nrow(paper)) clean_chr(paper$DOI) else NULL),
  associated_resource = faire_project$associated_resource,
  code_repo = faire_project$code_repo %or% "https://github.com/Geo-omics/GLAMR_omics_pipelines",
  sop_bioinformatics = faire_project$sop_bioinformatics,
  bioproject_accession = study$NCBI_BioProject %or% NULL,
  neg_cont_0_1 = as.integer(any(samp_meta$samp_category == "negative control")),
  pos_cont_0_1 = as.integer(any(samp_meta$samp_category == "positive control")),
  trim_method = "cutadapt (primer removal, code/pypelib amplicon pipeline)",
  merge_tool = "DADA2",
  error_rate_tool = "DADA2 learnErrors",
  chimera_check_method = "DADA2 removeBimeraDenovo (consensus)",
  tax_assign_cat = NULL,
  otu_raw_description = "ASVs from DADA2; no abundance filtering beyond DADA2 defaults",
  min_reads_cutoff = 1, min_reads_cutoff_unit = "reads"
) %>% compact()

assay_meta <- imap(run_data, function(r, spec) {
  l <- libs %>% filter(assay_name == spec)
  fwd <- mode_chr(l$F_primer); rev <- mode_chr(l$R_primer)
  pf <- primer_info(fwd %||% NA); pr <- primer_info(rev %||% NA)
  if (is.na(pf$sequence) || is.na(pr$sequence)) {
    dfw <- mode_chr(l$det_fwd); drv <- mode_chr(l$det_rev)
    warn("{spec}: no primer sequence in the sheet for {fwd %||% 'NA'}/{rev %||% 'NA'}; using the primers detected by the pipeline ({dfw}/{drv})")
    if (is.na(pf$sequence) && !is.na(dfw)) pf <- primer_info(dfw)
    if (is.na(pr$sequence) && !is.na(drv)) pr <- primer_info(drv)
  }
  model <- r$model
  subfrag <- mode_chr(str_remove(l$sheet_target, "^\\S+\\s*"))
  instr <- mode_chr(l$instrument_model) %or% mode_chr(l$sequencing_type)
  layout <- mode_chr(l$layout) %or% str_to_lower(mode_chr(l$sra_layout))
  list(
    assay_name = spec,
    pcr_0_1 = 1,
    targetTaxonomicAssay = glue("{target_gene_of[[model]] %||% model} amplicon sequencing ({target_spec_human(spec)})"),
    targetTaxonomicScope = target_scope_of[[model]],
    target_gene = target_gene_of[[model]] %||% model,
    target_subfragment = if (is.na(subfrag) || subfrag == "") NULL else subfrag,
    ampliconSize = assay_files[[spec]]$amplicon_len,
    pcr_primer_forward = pf$sequence, pcr_primer_reverse = pr$sequence,
    pcr_primer_name_forward = pf$primer_name, pcr_primer_name_reverse = pr$primer_name,
    pcr_primer_reference_forward = doi_of(pf$citation) %or% pf$citation,
    pcr_primer_reference_reverse = doi_of(pr$citation) %or% pr$citation,
    platform = mode_chr(l$platform),
    instrument = instr,
    lib_layout = if (!is.na(layout)) str_replace(layout, "paired", "paired end") %>% str_replace("single", "single end") else NULL,
    otu_clust_tool = "DADA2 (amplicon sequence variants, no clustering)",
    otu_clust_cutoff = 100,
    otu_db = paste(unique(na.omit(r$tax$tax_db)), collapse = "; "),
    otu_seq_comp_appr = paste(unique(na.omit(r$tax$classify_method)), collapse = "; "),
    tax_assign_cat = if (model %in% vsearch_models) "sequence similarity" else "sequence composition"
  ) %>% map(~ if (is.null(.x) || (length(.x) == 1 && is.na(.x))) NULL else .x) %>% compact()
})

project_terms <- unique(c(names(project_level), unlist(map(assay_meta, names))))
assay_names <- names(assay_meta)
proj_tab <- tibble(requirement_level_code = "", section = "", term_name = project_terms) %>%
  mutate(project_level = map_chr(term_name, ~ as.character(project_level[[.x]] %||% "")))
for (a in seq_along(assay_meta)) {
  proj_tab[[paste0("assay", a)]] <- map_chr(project_terms, ~ as.character(assay_meta[[a]][[.x]] %||% ""))
}
# GENERIC FAIRe lists all assay names in the project_level cell of assay_name
proj_tab$project_level[proj_tab$term_name == "assay_name"] <- paste(assay_names, collapse = " | ")

write_tsv(proj_tab, file.path(outdir, "faire/projectMetadata.tsv"), na = "")
write_tsv(samp_meta, file.path(outdir, "faire/sampleMetadata.tsv"), na = "")
write_tsv(erm, file.path(outdir, "faire/experimentRunMetadata.tsv"), na = "")

# ----------------------------------------------------------------------------------------------------------------
# eMoF template (one row per mapped measurement that has data)
# ----------------------------------------------------------------------------------------------------------------
emof <- mapping %>%
  filter(dwc_target == "emof", !is.na(ciglr_fair_e), ciglr_fair_e %in% names(samp_meta)) %>%
  distinct(ciglr_fair_e, .keep_all = TRUE) %>%
  transmute(verbatimMeasurementType = ciglr_fair_e,
            measurementType = coalesce(display_name, ciglr_fair_e),
            measurementValue = "",
            measurementUnit = if_else(str_detect(Units %||% "", regex("TRUE|FALSE", ignore_case = TRUE)), NA_character_, Units),
            measurementTypeID = emof_type_id,
            measurementValueID = NA_character_,
            measurementUnitID = emof_unit_id,
            measurementRemarks = NA_character_) %>%
  bind_rows(tibble(verbatimMeasurementType = "samp_category", measurementType = "Sample category",
                   measurementTypeID = "https://github.com/FAIR-eDNA/FAIRe_checklist"))
write_tsv(emof, file.path(outdir, "emof_fields.tsv"), na = "")

# ----------------------------------------------------------------------------------------------------------------
# EML config (edna2obis EML_config format) with sheet-derived defaults
# ----------------------------------------------------------------------------------------------------------------
eml$title <- eml$title %or% project_level$project_name
if (is.null(eml$abstract %or% NULL)) {
  eml$abstract <- paste0(
    "Amplicon sequencing (", paste(unique(unname(target_gene_of[runs$model])), collapse = ", "), ") occurrence records ",
    "for GLAMR project ", project, " (", study$`Location and Sampling Scheme` %or% "", "). ",
    if (!is.null(paper) && nrow(paper)) paste0("Original study: ", paper$Reference, ", ", paper$Title, ". ") else "",
    "Reads were processed with the GLAMR amplicon pipeline (cutadapt, DADA2).")
}
eml$short_name <- eml$short_name %or% project_id
eml$project <- eml$project %||% list()
eml$project$id <- eml$project$id %or% project_id
eml$publication_date <- eml$publication_date %or% format(Sys.Date())
yaml::write_yaml(list(eml_metadata = eml), file.path(outdir, "eml_config.yaml"))

# ----------------------------------------------------------------------------------------------------------------
# edna2obis configs (one per taxonomy API)
# ----------------------------------------------------------------------------------------------------------------
# Species-level filtering is done in process_run(); edna2obis's assays_to_skip_species_match drops the last
# lineage element regardless of rank, which would discard genera from our cleaned (variable-depth) lineages.
skip_species <- character()
loc_components <- intersect(c("station_id"), names(samp_meta))
for (api in c("GBIF", "WoRMS")) {
  cfg <- list(
    run_config_path = "config.yaml",
    metadata_format = "GENERIC",
    edna2obis_run_name = glue("{project_id}_{api}"),
    combined_metadata_file = FALSE,
    sampleMetadata_file = file.path(outdir, "faire/sampleMetadata.tsv"),
    experimentRunMetadata_file = file.path(outdir, "faire/experimentRunMetadata.tsv"),
    projectMetadata_file = file.path(outdir, "faire/projectMetadata.tsv"),
    field_name_row = 1L, project_and_analysis_header_rows_to_skip = 0L, field_name_column = 3L,
    field_names_row_asv = 1L, field_names_row_table = 1L,
    datafiles = imap(assay_files, ~ list(assay_name = .y, taxonomy_file = .x$taxonomy_file, abundance_file = .x$abundance_file)) %>%
      set_names(str_replace_all(names(assay_files), "[^A-Za-z0-9_]", "_")),
    control_sample_detection = list(column_name = "samp_category",
                                    control_values = if (opt$include_controls) list("__none__") else list("negative control", "positive control")),
    locationID_components = if (length(loc_components)) as.list(loc_components) else list("samp_name"),
    dwc_core_type = "event",
    taxonomic_api_source = api,
    gbif_match_limit = 3L,
    gbif_use_assignment_score_for_selection = TRUE,
    gbif_return_higher_classification = FALSE,
    assays_to_skip_species_match = as.list(skip_species),
    worms_min_ranks_matched = 1L,
    worms_max_walkup_steps = 8L,
    worms_return_all_matches = TRUE,           # freshwater: keep non-marine WoRMS matches
    worms_consider_unaccepted_for_selection = FALSE,
    worms_return_higher_classification = FALSE,
    use_local_reference_database = FALSE,
    worms_n_proc = 4L, gbif_n_proc = 4L,
    output_dir = file.path(outdir, glue("edna2obis_{api}"), ""),
    emof_enabled = TRUE,
    emof_template_path = file.path(outdir, "emof_fields.tsv"),
    eml_enabled = TRUE,
    eml_config_path = file.path(outdir, "eml_config.yaml"),
    split_output_by_short_name = FALSE,
    include_performance_metrics_in_output = FALSE)
  if (!length(skip_species)) cfg$assays_to_skip_species_match <- list()
  # true/false rather than R yaml's yes/no, so any YAML parser reads them the same way
  yaml::write_yaml(cfg, file.path(outdir, glue("edna2obis_config_{api}.yaml")),
                   handlers = list(logical = function(x) structure(ifelse(x, "true", "false"), class = "verbatim")))
}

# ----------------------------------------------------------------------------------------------------------------
# Summary and README
# ----------------------------------------------------------------------------------------------------------------
summary_tab <- imap_dfr(assay_files, ~ tibble(assay_name = .y, n_libraries = .x$n_lib, n_asvs = .x$n_asv,
                                               n_reads = .x$n_reads, asvs_without_any_name = .x$unassigned,
                                               median_asv_length = .x$amplicon_len)) %>%
  left_join(erm %>% left_join(samp_meta %>% select(samp_name, samp_category), by = "samp_name") %>%
              count(assay_name, samp_category) %>% pivot_wider(names_from = samp_category, values_from = n, names_prefix = "libs_"),
            by = "assay_name")
write_tsv(summary_tab, file.path(outdir, "export_summary.tsv"))
write_lines(c(glue("# glamr_to_faire.R warnings for {project} ({Sys.time()})"), warnings_log), file.path(outdir, "export_warnings.txt"))

readme <- c(
  glue("# GLAMR {project} Darwin Core export ({format(Sys.Date())})"),
  "",
  "Built by `code/darwin_core/glamr_to_faire.R`. Next steps:",
  "",
  "```bash",
  glue("code/darwin_core/run_edna2obis.sh {outdir}            # builds the DwC-A (GBIF and WoRMS taxonomy)"),
  "```",
  "",
  "## Contents",
  "- `faire/`: FAIRe projectMetadata, sampleMetadata, experimentRunMetadata (GENERIC FAIRe layout).",
  "  These also feed GBIF's Metabarcoding Data Toolkit (FAIRe import) and FAIRe2NCBI.",
  "- `asv/`: per-assay ASV taxonomy and abundance tables. `seq_id` is the MD5 of the ASV sequence (GBIF `taxonID` = `ASV:<md5>`).",
  "  `verbatimIdentification` is the cleaned lineage (reference-DB placeholders and informal clade names removed, see",
  "  `code/lib/amplicon_taxonomy_clean.R`) with 'Candidatus' prefixes dropped, since GBIF and WoRMS list those taxa without it; `taxonomy` keeps the raw lineage.",
  "- `emof_fields.tsv`: measurements exported to the eMoF extension (from the metadata mapping).",
  "- `eml_config.yaml`: dataset metadata for `eml.xml`. **Review before publishing.**",
  "- `source/`: the master-sheet snapshot this export was built from.",
  "- `export_summary.tsv`, `export_warnings.txt`.",
  "",
  "## Summary",
  "",
  knitr::kable(summary_tab, format = "pipe"),
  "",
  "## Warnings",
  if (length(warnings_log)) paste("-", warnings_log) else "None.")
write_lines(readme, file.path(outdir, "README.md"))
msg("Done: {outdir}")
