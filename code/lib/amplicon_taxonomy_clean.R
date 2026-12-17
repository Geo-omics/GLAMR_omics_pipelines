# Shared helpers for reading and cleaning GLAMR amplicon taxonomy (DADA2 assignTaxonomy / vsearch LCA output).
#
# Pure functions (no side effects beyond reading the files you point them at). Source with:
#   source(file.path(glamr_dir, "code/lib/amplicon_taxonomy_clean.R"))
#
# Used by the Darwin Core export (code/darwin_core/) and the NCBI taxid mapping (code/amplicon_ncbi_map.R,
# rules amplicon_taxdb_ncbi_map / amplicon_ncbi_taxid). Changing clean_taxon_names() semantics (e.g. the
# keep_informal default) changes the NCBI maps in data/reference/amplicons/ncbi_map/: re-run those rules.
# Requires tidyverse (readr, dplyr, tidyr, stringr, purrr) and digest.
#
# The reference DBs each have their own placeholder conventions; clean_taxon_names() turns those into NA so
# that the deepest *real* name can be passed to a name matcher (GBIF, WoRMS, NCBI):
#   SILVA 138.2  "Incertae Sedis", "Gammaproteobacteria Incertae Sedis", "uncultured", "metagenome",
#                informal clades ("hgcI clade", "NS11-12 marine group", "Subgroup 22", "KD4-96"),
#                strain suffixes ("Cyanobium PCC-6307" -> "Cyanobium"), species as bare epithets ("limnetica")
#   PR2 5.1.1    "_X", "_XX", "_XXX" placeholders ("Chlorophyta_X", "Perkinsida_XXX_sp."), "Genus_sp.",
#                numbered clades ("Peritrichia_2"), underscores in binomials ("Cryptomonas_curvata")
#   UNITE 2025   "Eukaryota_kgd_Incertae_sedis", "Cercozoa_cls_Incertae_sedis", "Urotricha_sp", "k__" prefixes
#   MIDORI2      rank-named placeholders ("phylum_Cryptophyceae", "order_family_Choricystis")

suppressPackageStartupMessages({
  library(dplyr)
  library(stringr)
})

# Native rank columns used by each reference DB (as written by code/dada2_assign_taxonomy.R and
# code/vsearch_lca_taxonomy.R). Mirrors amplicon_taxonomy_levels in config/default.conf.
taxonomy_ranks_default <- c("Kingdom", "Phylum", "Class", "Order", "Family", "Genus", "Species")

# Values that mean "no assignment" in any DB
.tax_na_values <- c("", "NA", "na", "NaN", "nan", "unassigned", "Unassigned", "unclassified", "Unclassified",
                    "unidentified", "Unidentified", "unknown", "Unknown", "uncultured", "Uncultured",
                    "metagenome", "environmental sample")

#' Read a GLAMR DADA2 taxonomy table.
#'
#' Handles both layouts: current runs key rows by local ASV id (tasvN, column asv_id); older runs key rows by
#' the ASV sequence (first column, often unnamed). Returns a tibble with asv_id (may be NA for sequence-keyed
#' files), sequence (NA unless sequence-keyed) and the rank columns as character.
read_dada2_taxonomy <- function(path) {
  tax <- readr::read_tsv(path, col_types = readr::cols(.default = "c"), na = character(), progress = FALSE)
  first <- names(tax)[1]
  key <- tax[[1]]
  seq_keyed <- length(key) > 0 && all(str_detect(key[seq_len(min(50, length(key)))], "^[ACGTRYSWKMBDHVN]{30,}$"))
  tax <- tax %>% rename(.key = all_of(first))
  if (seq_keyed) {
    tax %>% transmute(asv_id = NA_character_, sequence = .key, across(-.key))
  } else {
    tax %>% transmute(asv_id = .key, sequence = NA_character_, across(-.key))
  }
}

#' Read asvs.fasta (or rep_seqs.fasta) into a tibble: asv_id, sequence, header, opposite_strand, md5.
#' md5 is the hex MD5 of the upper-case sequence, the cross-dataset ASV id (same as GBIF's "ASV:<md5>").
read_asv_fasta <- function(path) {
  l <- readr::read_lines(path, progress = FALSE)
  hdr_i <- which(str_starts(l, ">"))
  if (!length(hdr_i)) return(tibble(asv_id = character(), sequence = character(), header = character(),
                                    opposite_strand = logical(), md5 = character()))
  ends <- c(hdr_i[-1] - 1, length(l))
  seqs <- purrr::map2_chr(hdr_i + 1, ends, ~ if (.x > .y) "" else paste(l[.x:.y], collapse = ""))
  hdr <- str_remove(l[hdr_i], "^>")
  tibble(asv_id = str_extract(hdr, "^\\S+"),
         sequence = toupper(seqs),
         header = hdr,
         opposite_strand = str_detect(hdr, "opposite_strand"),
         md5 = asv_md5(seqs))
}

#' MD5 of ASV sequences (upper-cased, no whitespace), vectorised.
asv_md5 <- function(seqs) {
  vapply(toupper(str_remove_all(seqs, "\\s")), digest::digest, character(1), algo = "md5", serialize = FALSE,
         USE.NAMES = FALSE)
}

#' Is a cleaned name a plausible Linnean name for a given rank?
#' Uninomials: one capitalised word (letters/hyphens), optionally prefixed by "Candidatus".
#' Species: Genus + lower-case epithet (optionally "Candidatus Genus epithet").
is_linnean <- function(x, rank_is_species = FALSE) {
  if (rank_is_species) {
    str_detect(x %|na|% "", "^(Candidatus )?[A-Z][a-z]+(-[a-z]+)? [a-z][a-z-]+( [a-z][a-z-]+)?$")
  } else {
    str_detect(x %|na|% "", "^(Candidatus )?[A-Z][a-z]+(-[a-z]+)?$")
  }
}

`%|na|%` <- function(x, y) ifelse(is.na(x), y, x)

#' Clean one rank's worth of taxon names to something a name matcher can use.
#'
#' @param x character vector of names for a single rank
#' @param rank_is_species TRUE for the species column
#' @param genus for the species column: the (raw) genus, used to complete bare epithets (SILVA addSpecies)
#' @param keep_informal FALSE (default) sets non-Linnean names (SILVA clades, PR2 numbered clades) to NA;
#'   TRUE keeps them (after placeholder removal), for display.
#' @param db optional DB label (silva, pr2, unite, midori2); currently informational only
#' @return character vector of the same length, NA where there is no usable name. Positions are kept: a
#'   placeholder at one rank never removes named ranks below it.
clean_taxon_names <- function(x, rank_is_species = FALSE, genus = NULL, keep_informal = FALSE, db = NULL) {
  # db ("silva", "pr2", "unite", "midori2") is accepted for callers' clarity; the rules below are safe for all DBs
  # and are applied regardless, since GLAMR outputs mix DBs (e.g. PR2 organelle reclassification of SILVA runs).
  x <- str_squish(as.character(x))
  x[x %in% .tax_na_values] <- NA_character_
  x <- x %>%
    # PR2 organelle labels on every rank of organelle-derived reference sequences: "Chlorophyta:plas"
    str_remove(":(plas|mito|apic|chro|nucl)$") %>%
    # rank prefixes: k__Fungi, p__Ascomycota, d__Bacteria (UNITE / GTDB / QIIME style)
    str_remove("^[a-z]__") %>%
    # MIDORI2 placeholders for missing ranks: phylum_Cryptophyceae, order_family_Choricystis
    { if_else(str_detect(., "^(kingdom|phylum|class|order|family|genus|species)_"), NA_character_, .) } %>%
    # UNITE placeholders: Eukaryota_kgd_Incertae_sedis, Cercozoa_cls_Incertae_sedis
    { if_else(str_detect(., "_(kgd|phy|cls|ord|fam|gen)_"), NA_character_, .) } %>%
    # PR2 placeholders: Chlorophyta_X, Perkinsida_XXX, Perkinsida_XXX_sp., Strobilidiidae_X_sp.
    { if_else(str_detect(., "_X+(_sp\\.?)?$|_X+_"), NA_character_, .) } %>%
    # SILVA incertae sedis: "Incertae Sedis", "Gammaproteobacteria Incertae Sedis"
    { if_else(str_detect(., regex("incertae[ _]sedis", ignore_case = TRUE)), NA_character_, .) } %>%
    # uncultured / unidentified / metagenome anywhere in the name
    { if_else(str_detect(., regex("uncultured|unidentified|unclassified|metagenome|environmental|^unknown", ignore_case = TRUE)),
              NA_character_, .) } %>%
    str_replace_all("_", " ") %>%
    str_squish()

  if (rank_is_species) {
    # "Genus sp.", "Genus sp", "Genus spp." -> no species
    x[str_detect(x %|na|% "", "\\s(sp|spp|cf|aff)\\.?(\\s|$)")] <- NA_character_
    # SILVA addSpecies gives bare epithets ("limnetica"), sometimes "epithet1/epithet2" -> genus + epithet
    if (!is.null(genus)) {
      g <- clean_taxon_names(genus, keep_informal = FALSE)
      bare <- !is.na(x) & str_detect(x, "^[a-z][a-z-]+$")
      x[bare & !is.na(g)] <- paste(g[bare & !is.na(g)], x[bare & !is.na(g)])
      x[bare & is.na(g)] <- NA_character_
      x[!is.na(x) & str_detect(x, "/")] <- NA_character_   # ambiguous multi-species calls
    }
    if (!keep_informal) x[!is_linnean(x, rank_is_species = TRUE)] <- NA_character_
  } else {
    # strain/qualifier suffixes on an otherwise valid uninomial: "Cyanobium PCC-6307", "Acidobacteriaceae (Subgroup 1)"
    first_tok <- str_extract(x, "^(Candidatus )?[A-Z][a-z]+")
    qual <- !is.na(x) & !is.na(first_tok) & first_tok != x &
      str_detect(str_sub(x, nchar(first_tok %|na|% "") + 1), "^\\s*(\\(|[A-Z]+[- ]?[0-9]|sp\\.?\\s|str\\.)")
    x[qual] <- first_tok[qual]
    # informal group words that look like uninomials ("Subgroup 22" never gets here, but "Clade", "Group" might)
    x[str_detect(x %|na|% "", regex("^(Candidatus )?(Subgroup|Clade|Group|Lineage|Cluster|Unknown|Other)\\b", ignore_case = TRUE))] <- NA_character_
    if (!keep_informal) x[!is_linnean(x)] <- NA_character_
  }
  x
}

#' PR2 organelle label of each name ("plas", "mito", "apic", "chro", "nucl"), NA when there is none.
#' PR2 marks every rank of organelle-derived reference sequences, e.g. "Chlorophyta_X:plas".
pr2_organelle_label <- function(x) str_match(as.character(x), ":(plas|mito|apic|chro|nucl)$")[, 2]

#' Clean all rank columns of a taxonomy tibble.
#' @param tax tibble from read_dada2_taxonomy()
#' @param ranks native rank column names, in order (highest first). Default: all non-id columns.
#' @return tax with each rank column cleaned, plus best_name / best_rank (deepest non-NA cleaned rank),
#'   lineage_clean (";"-joined cleaned names) and lineage_verbatim (";"-joined raw names).
clean_taxonomy <- function(tax, ranks = NULL, keep_informal = FALSE) {
  ranks <- ranks %||% setdiff(names(tax), c("asv_id", "sequence"))
  raw <- tax
  species_col <- ranks[str_detect(ranks, regex("^species$", ignore_case = TRUE))]
  genus_col <- ranks[str_detect(ranks, regex("^genus$", ignore_case = TRUE))]
  for (r in ranks) {
    is_sp <- r %in% species_col
    tax[[r]] <- clean_taxon_names(raw[[r]], rank_is_species = is_sp,
                                  genus = if (is_sp && length(genus_col)) raw[[genus_col]] else NULL,
                                  keep_informal = keep_informal)
  }
  # names below an NA rank are kept (e.g. PR2 "Chlorophyta_X" family with a real genus): matchers walk up
  m <- as.matrix(tax[ranks])
  deepest <- apply(m, 1, function(v) { i <- which(!is.na(v)); if (length(i)) max(i) else NA_integer_ })
  tax$best_name <- ifelse(is.na(deepest), NA_character_, m[cbind(seq_len(nrow(m)), pmax(deepest, 1L))])
  tax$best_rank <- ifelse(is.na(deepest), NA_character_, ranks[pmax(deepest, 1L)])
  tax$lineage_clean <- apply(m, 1, function(v) paste(v[!is.na(v)], collapse = ";"))
  rawm <- as.matrix(raw[ranks])
  tax$lineage_verbatim <- apply(rawm, 1, function(v) {
    v <- v[!is.na(v) & !v %in% .tax_na_values]
    paste(v, collapse = ";")
  })
  tax
}

#' Native rank names of a taxonomy file's DB, from config/default.conf amplicon_taxonomy_levels.
#' model: HMM model name (e.g. "18S_rRNA_euk"); levels: parsed amplicon_taxonomy_levels list (may be NULL).
taxonomy_ranks_for_model <- function(model, levels = NULL) {
  l <- levels[[model]]
  if (is.null(l)) taxonomy_ranks_default else str_split_1(l, ",") %>% str_trim()
}

if (!exists("%||%")) `%||%` <- function(x, y) if (is.null(x)) y else x
