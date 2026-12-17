#!/usr/bin/env Rscript
"Map amplicon taxonomy (SILVA, PR2, UNITE, MIDORI2) onto NCBI taxonomy.

The website (mibios) uses NCBI taxonomy as its backbone, while the amplicon
pipeline classifies against the best reference DB for each marker.  This
script translates native lineages into NCBI taxids, keeping the native lineage
alongside.

build:  map every lineage prefix found in a DADA2-formatted reference fasta to
        an NCBI taxid.  Names are matched rank by rank from the root down
        against NCBI scientific names and synonyms; a match is only accepted
        if it descends from the taxid accepted at the rank above (resolves
        homonyms).  Unmatched names (environmental clades, PR2 _X placeholders,
        etc.) keep the taxid of the deepest matched ancestor.  For MIDORI2,
        which ships NCBI taxids in its headers, pass the with-taxid fasta as
        taxid-ref and taxids are used directly.

assign: give each ASV of a taxonomy.tsv (asv_id + rank columns) the NCBI
        taxid of its lineage, optionally replacing the lineage of organelle
        ASVs with their host lineage (taxonomy_plastid.tsv etc.).

Usage:
  amplicon_ncbi_map.R build --ref=<fasta> --taxdump=<dir> --output=<tsv> [--tax-levels=<ranks>] [--taxid-ref=<fasta>] [--overrides=<tsv>]
  amplicon_ncbi_map.R assign --taxonomy=<tsv> --map=<tsv> --db=<name> --output=<tsv> [--organelle=<spec>...]

Options:
  --ref=<fasta>        DADA2 reference fasta (headers are ;-separated lineages)
  --tax-levels=<ranks> Comma-separated rank names of the reference lineages,
                       the Species and Genus ranks get species handling
                       [default: Kingdom,Phylum,Class,Order,Family,Genus,Species]
  --taxid-ref=<fasta>  Same lineages with NCBI taxids appended to each name
                       (Name_123), e.g. MIDORI2 *_DADA2.fasta.gz
  --taxdump=<dir>      NCBI taxdump directory (nodes.dmp, names.dmp, merged.dmp)
  --overrides=<tsv>    Curated overrides: refdb_pattern, native_name, action
                       (map|skip|unassign), ncbi_taxid, comment
  --output=<tsv>       Output table
  --taxonomy=<tsv>     ASV taxonomy (asv_id, then one column per rank)
  --map=<tsv>          Lineage map from 'build'
  --db=<name>          Name of the reference DB, written to the native_db column
  --organelle=<spec>   name,taxonomy.tsv,map.tsv,db: ASVs found in this
                       taxonomy file get its lineage instead (repeatable)
" -> doc

suppressPackageStartupMessages({
  library(docopt)
  library(data.table)
})

opt <- docopt(doc)
NA_INT <- NA_integer_

# shared name cleaning with the Darwin Core export: placeholders (PR2 _X, UNITE
# *_Incertae_sedis, uncultured, ...) become NA, SILVA epithets get their genus
script_dir <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])))
source(file.path(script_dir, "lib", "amplicon_taxonomy_clean.R"))

read_fasta_headers <- function(path) {
  h <- fread(cmd = sprintf("zcat -f '%s' | grep '^>' | cut -c2-", path),
             sep = "", header = FALSE, quote = "", col.names = "h")$h
  unique(sub(";+$", "", h))
}

read_dmp <- function(path, cols, select) {
  fread(cmd = sprintf("sed -e 's/\\t|$//' -e 's/\\t|\\t/\\t/g' '%s'", path),
        sep = "\t", header = FALSE, quote = "", select = select,
        col.names = cols, fill = TRUE)
}

load_taxdump <- function(dir) {
  message("reading taxdump from ", dir)
  nodes <- read_dmp(file.path(dir, "nodes.dmp"), c("taxid", "parent", "rank"), 1:3)
  names <- read_dmp(file.path(dir, "names.dmp"), c("taxid", "name", "class"), c(1, 2, 4))
  merged <- read_dmp(file.path(dir, "merged.dmp"), c("old", "new"), 1:2)
  parent <- integer(max(nodes$taxid, merged$old))
  parent[nodes$taxid] <- nodes$parent
  rank <- character(length(parent))
  rank[nodes$taxid] <- nodes$rank
  sci <- names[class == "scientific name"]
  sciname <- character(length(parent))
  sciname[sci$taxid] <- sci$name
  lookup <- names[class %in% c("scientific name", "synonym", "equivalent name")]
  lookup[, `:=`(key = tolower(name), is_sci = class == "scientific name")]
  # SILVA/PR2 often drop the Candidatus prefix that NCBI uses
  cand_names <- lookup[grepl("^candidatus ", key)]
  cand_names[, key := sub("^candidatus ", "", key)]
  lookup <- unique(rbind(lookup, cand_names)[, .(key, taxid, is_sci)])
  # several name classes of one taxid may share the key
  lookup <- lookup[, .(is_sci = any(is_sci)), by = .(key, taxid)]
  setkey(lookup, key)
  list(parent = parent, rank = rank, sciname = sciname, lookup = lookup,
       merged = setNames(merged$new, merged$old))
}

# steps from each taxid up to its ancestor anc (NA if anc isn't an ancestor)
dist_to_ancestor <- function(taxid, anc, parent) {
  d <- rep(NA_INT, length(taxid))
  cur <- taxid
  for (step in 0:200) {
    hit <- is.na(d) & cur == anc
    d[hit] <- step
    todo <- is.na(d) & cur != 1L & cur != 0L
    if (!any(todo)) break
    cur[todo] <- parent[cur[todo]]
    cur[!todo] <- 0L
  }
  d
}

read_overrides <- function(path, refdb) {
  if (is.null(path) || !file.exists(path)) {
    return(data.table(native_name = character(), action = character(), ncbi_taxid = integer()))
  }
  ov <- fread(path, sep = "\t", quote = "", colClasses = c(ncbi_taxid = "integer"))
  ov <- ov[vapply(refdb_pattern, function(p) grepl(p, refdb), logical(1))]
  ov[, .(native_name, action, ncbi_taxid)]
}

build_map <- function(ref, taxdump, out, tax_levels, taxid_ref = NULL, overrides = NULL) {
  refdb <- sub("\\.(fa|fasta|fna)(\\.gz)?$", "", basename(ref))
  td <- load_taxdump(taxdump)

  if (!is.null(taxid_ref)) {
    message("reading taxids from ", taxid_ref)
    lin <- read_fasta_headers(taxid_ref)
    parts <- strsplit(lin, ";", fixed = TRUE)
    dt <- data.table(
      lid = rep(seq_along(parts), lengths(parts)),
      depth = unlist(lapply(lengths(parts), seq_len)),
      raw = unlist(parts)
    )
    dt[, `:=`(name = sub("_[0-9]+$", "", raw),
              taxid = as.integer(sub("^.*_([0-9]+)$", "\\1", raw)))]
    dt[, native_lineage := Reduce(function(a, b) paste(a, b, sep = ";"), name, accumulate = TRUE), by = lid]
    map <- unique(dt[, .(native_lineage, depth, taxid)], by = "native_lineage")
    # check the fasta used for classification has the same lineages
    plain <- read_fasta_headers(ref)
    full <- unique(dt[, .(native_lineage = native_lineage[.N]), by = lid]$native_lineage)
    missing <- setdiff(plain, full)
    if (length(missing)) {
      warning(length(missing), " lineages in ", ref, " have no taxid in ", taxid_ref,
              ", e.g. ", paste(head(missing, 3), collapse = " | "))
    }
    # resolve merged taxids, drop deleted ones
    m <- !is.na(td$merged[as.character(map$taxid)])
    map[m, taxid := as.integer(td$merged[as.character(taxid)])]
    map[, method := fifelse(m, "taxid_from_db_merged", "taxid_from_db")]
    map[taxid > length(td$parent) | td$parent[pmin(taxid, length(td$parent))] == 0L,
        `:=`(taxid = NA_INT, method = "taxid_from_db_deleted")]
    map[, matched_depth := depth]
    # deleted taxids: use the nearest ancestor's taxid
    setorder(map, depth)
    for (k in sort(unique(map[is.na(taxid) & depth > 1, depth]))) {
      fix <- map[depth == k & is.na(taxid), .(native_lineage, parent = sub(";[^;]*$", "", native_lineage))]
      fix <- map[fix, on = .(native_lineage = parent), .(native_lineage = i.native_lineage,
                                                          p_taxid = taxid, p_depth = matched_depth)]
      map[fix, on = "native_lineage", `:=`(taxid = i.p_taxid, matched_depth = i.p_depth,
                                          method = "taxid_from_db_deleted;ancestor_fallback")]
    }
  } else {
    lin <- read_fasta_headers(ref)
    parts <- strsplit(lin, ";", fixed = TRUE)
    dt <- data.table(
      lid = rep(seq_along(parts), lengths(parts)),
      depth = unlist(lapply(lengths(parts), seq_len)),
      name = unlist(parts)
    )
    dt[, native_lineage := Reduce(function(a, b) paste(a, b, sep = ";"), name, accumulate = TRUE), by = lid]
    dt[, prev_name := shift(name), by = lid]
    dt[, parent_lineage := shift(native_lineage), by = lid]
    nodes <- unique(dt[, .(native_lineage, parent_lineage, depth, name, prev_name)], by = "native_lineage")
    ranks <- strsplit(tax_levels, ",", fixed = TRUE)[[1]]
    if (max(nodes$depth) > length(ranks)) {
      stop("lineages are deeper (", max(nodes$depth), ") than --tax-levels (", length(ranks), ")")
    }
    nodes[, is_species := tolower(ranks[depth]) == "species"]
    nodes[, query := NA_character_]
    # (clean_taxon_names also strips PR2's organelle suffixes, e.g. Chlorophyta:plas)
    nodes[(!is_species), query := clean_taxon_names(name)]
    nodes[(is_species), query := clean_taxon_names(name, rank_is_species = TRUE, genus = prev_name)]
    nodes[, placeholder := is.na(query)]
    nodes[, query := tolower(query)]

    ov <- read_overrides(overrides, refdb)
    nodes <- merge(nodes, ov, by.x = "name", by.y = "native_name", all.x = TRUE, sort = FALSE)
    nodes[action == "skip", placeholder := TRUE]

    nodes[, `:=`(taxid = NA_INT, matched_depth = NA_INT, method = NA_character_, top = NA_INT)]
    setkey(nodes, native_lineage)
    for (k in seq_len(max(nodes$depth))) {
      cur <- nodes[depth == k]
      if (k == 1) {
        cur[, `:=`(anc = NA_INT, anc_depth = NA_INT, anc_method = "unassigned", anc_top = NA_INT)]
      } else {
        par <- nodes[depth == k - 1, .(parent_lineage = native_lineage, anc = taxid,
                                       anc_depth = matched_depth, anc_method = method,
                                       anc_top = top)]
        cur <- par[cur, on = "parent_lineage"]
      }
      # default: inherit from the parent lineage
      cur[, `:=`(taxid = anc, matched_depth = anc_depth,
                 method = fifelse(is.na(anc), anc_method, "ancestor_fallback"))]
      # descendants of an override-unassigned lineage stay unassigned
      blocked <- cur$anc_method == "unassigned_override"
      cur[action == "unassign" & !blocked, `:=`(taxid = NA_INT, matched_depth = NA_INT,
                                                method = "unassigned_override")]
      cur[action == "map" & !blocked, `:=`(taxid = ncbi_taxid, matched_depth = k, method = "override")]

      todo <- cur[is.na(action) & !placeholder & !blocked,
                  .(native_lineage, query, anc = fifelse(is.na(anc), 1L, anc),
                    top = fifelse(is.na(anc_top), 1L, anc_top))]
      if (nrow(todo)) {
        cand <- td$lookup[todo, on = .(key = query), nomatch = NULL, allow.cartesian = TRUE]
        cand[, dist := dist_to_ancestor(taxid, anc, td$parent)]
        cand <- cand[!is.na(dist)]
        # prefer scientific names, then the candidate closest to the ancestor
        setorder(cand, native_lineage, -is_sci, dist)
        best <- cand[, .(taxid = taxid[1], is_sci = is_sci[1], n_cand = uniqueN(taxid),
                         tied = sum(is_sci == is_sci[1] & dist == dist[1]) > 1),
                     by = native_lineage]
        n_amb <- sum(best$tied)
        best <- best[!(tied)]
        best[, m := fifelse(n_cand > 1, "homonym_resolved", fifelse(is_sci, "exact", "synonym"))]
        cur[best, on = "native_lineage", `:=`(taxid = i.taxid, matched_depth = k, method = i.m)]
        if (n_amb) message(sprintf("depth %d: %d names ambiguous, kept ancestor", k, n_amb))

        # Reference DB and NCBI disagree on the placement (e.g. a class under
        # another phylum): retry under the top-level taxon (domain) of the
        # lineage, accepting only names with a single candidate there
        retry <- todo[!native_lineage %in% cand$native_lineage & top != anc]
        if (nrow(retry)) {
          rc <- td$lookup[retry, on = .(key = query), nomatch = NULL, allow.cartesian = TRUE]
          rc[, dist := dist_to_ancestor(taxid, top, td$parent)]
          rc <- rc[!is.na(dist)]
          rc <- rc[, .(taxid = taxid[1], n = uniqueN(taxid)), by = native_lineage][n == 1]
          cur[rc, on = "native_lineage", `:=`(taxid = i.taxid, matched_depth = k, method = "exact_relaxed")]
          message(sprintf("depth %d: %d names matched outside the ancestor's subtree", k, nrow(rc)))
        }
      }
      cur[, top := fifelse(is.na(anc_top), taxid, anc_top)]
      nodes[cur, on = "native_lineage",
            `:=`(taxid = i.taxid, matched_depth = i.matched_depth, method = i.method, top = i.top)]
      message(sprintf("depth %d: %d lineages, %d matched at this rank", k, nrow(cur),
                      sum(cur$matched_depth == k, na.rm = TRUE)))
    }
    map <- nodes[, .(native_lineage, depth, taxid, matched_depth, method)]
  }

  ok <- !is.na(map$taxid)
  map[, `:=`(ncbi_name = NA_character_, ncbi_rank = NA_character_)]
  map[ok, `:=`(ncbi_name = td$sciname[taxid], ncbi_rank = td$rank[taxid])]
  setnames(map, c("taxid", "matched_depth"), c("ncbi_taxid", "matched_native_depth"))
  setcolorder(map, c("native_lineage", "depth", "ncbi_taxid", "ncbi_name", "ncbi_rank",
                     "matched_native_depth", "method"))
  setorder(map, native_lineage)
  dir.create(dirname(out), showWarnings = FALSE, recursive = TRUE)
  fwrite(map, out, sep = "\t", quote = FALSE, na = "NA")
  message("summary of methods:")
  print(map[, .N, by = method][order(-N)])
}

lineage_keys <- function(tax) {
  ranks <- setdiff(names(tax), "asv_id")
  m <- as.matrix(tax[, ..ranks])
  m[m == "" | m == "NA"] <- NA
  apply(m, 1, function(x) {
    first_na <- which(is.na(x))[1]
    if (!is.na(first_na)) x <- x[seq_len(first_na - 1)]
    if (length(x)) paste(x, collapse = ";") else NA_character_
  })
}

assign_taxids <- function(taxonomy, map_path, db, out, organelles) {
  read_tax <- function(p) fread(p, sep = "\t", quote = "", na.strings = c("NA", ""), colClasses = "character")
  load_map <- function(p) fread(p, sep = "\t", quote = "", na.strings = "NA")
  lookup <- function(dt, map, ranks) {
    dt[, key := native_lineage]
    dt[, prefix_fallback := FALSE]
    res <- map[dt, on = .(native_lineage = key)]
    # lineages not in the map (shouldn't happen): retry with shorter prefixes
    for (i in 1:20) {
      miss <- is.na(res$depth) & !is.na(res$native_lineage)
      if (!any(miss)) break
      dt[miss, `:=`(key = sub(";[^;]*$", "", key), prefix_fallback = TRUE)]
      dt[miss & !grepl(";", native_lineage) & i > 1, key := NA_character_]
      res <- map[dt, on = .(native_lineage = key)]
    }
    res[, native_lineage := dt$native_lineage]
    res[, method := fcase(is.na(dt$native_lineage), "unassigned",
                          dt$prefix_fallback, paste0(method, ";prefix_fallback"),
                          default = method)]
    res[, matched_native_rank := ranks[matched_native_depth]]
    res
  }

  tax <- read_tax(taxonomy)
  ranks <- setdiff(names(tax), "asv_id")
  tx <- data.table(asv_id = tax$asv_id, native_lineage = lineage_keys(tax))
  res <- lookup(tx, load_map(map_path), ranks)
  res[, `:=`(native_db = db, organelle = NA_character_)]

  for (spec in organelles) {
    f <- strsplit(spec, ",", fixed = TRUE)[[1]]
    stopifnot(length(f) == 4)
    otax <- read_tax(f[2])
    if (!nrow(otax)) next
    oranks <- setdiff(names(otax), "asv_id")
    ox <- data.table(asv_id = otax$asv_id, native_lineage = lineage_keys(otax))
    ores <- lookup(ox, load_map(f[3]), oranks)
    ores[, `:=`(native_db = f[4], organelle = f[1])]
    res <- rbind(res[!asv_id %in% ores$asv_id], ores, fill = TRUE)
  }

  res <- res[match(tax$asv_id, asv_id),
             .(asv_id, ncbi_taxid, ncbi_name, ncbi_rank, native_db, native_lineage,
               matched_native_rank, method, organelle)]
  fwrite(res, out, sep = "\t", quote = FALSE, na = "NA")
  message(sprintf("%d ASVs, %d with an NCBI taxid", nrow(res), sum(!is.na(res$ncbi_taxid))))
}

if (opt$build) {
  build_map(opt$ref, opt$taxdump, opt$output, opt$tax_levels, opt$taxid_ref, opt$overrides)
} else if (opt$assign) {
  assign_taxids(opt$taxonomy, opt$map, opt$db, opt$output, opt$organelle)
}
