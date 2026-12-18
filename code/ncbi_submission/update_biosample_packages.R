#!/usr/bin/env Rscript
"Refresh the NCBI BioSample package attribute table used by stage_ncbi_submission.R.

Downloads NCBI's attribute definitions and writes one row per (package, attribute)
for the MIMS, MIMARKS, and MIMAG packages, with use (mandatory/optional) and the
'at least one of' group (e.g. host-associated packages).

Usage:
  update_biosample_packages.R [--out FILE] [--xml FILE]

Options:
  --out FILE   Output TSV [default: config/ncbi_submission/biosample_package_attributes.tsv]
  --xml FILE   Use a local copy of https://www.ncbi.nlm.nih.gov/biosample/docs/attributes/?format=xml
" -> doc

suppressPackageStartupMessages({library(tidyverse); library(xml2)})
opt <- docopt::docopt(doc)

xml_fp <- opt$xml
if (is.null(xml_fp)) {
  xml_fp <- tempfile(fileext = ".xml")
  download.file("https://www.ncbi.nlm.nih.gov/biosample/docs/attributes/?format=xml", xml_fp, quiet = TRUE)
}
x <- read_xml(xml_fp)

attrs <- xml_find_all(x, "//Attribute") %>%
  map_dfr(function(a) {
    pk <- xml_find_all(a, "Package")
    if (length(pk) == 0) return(NULL)
    tibble(attribute   = xml_text(xml_find_first(a, "HarmonizedName")),
           format      = xml_text(xml_find_first(a, "Format")),
           description = xml_text(xml_find_first(a, "Description")) %>% str_squish(),
           package     = xml_text(pk),
           use         = xml_attr(pk, "use"),
           group_name  = xml_attr(pk, "group_name"))
  }) %>%
  filter(str_detect(package, "^(MIMS|MIMARKS|MIMAG)\\.")) %>%
  # group_name on mandatory rows is the env package name; 'either_one_mandatory' rows
  # (use = "either_one_mandatory") share a group that needs at least one value.
  arrange(package, desc(use == "mandatory"), attribute)

write_tsv(attrs, opt$out, na = "")
message("Wrote ", nrow(attrs), " rows for ", n_distinct(attrs$package), " packages to ", opt$out)
