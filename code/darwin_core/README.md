# GLAMR amplicons → Darwin Core (GBIF / OBIS)

This directory exports GLAMR amplicon results (DADA2 ASVs, taxonomy, and sample metadata) as Darwin Core Archives (DwC-A).
It uses only files: the DADA2 outputs and a snapshot of the master sheet. It does not read Postgres.

```
data/projects/{set}/dada2.*/  ─┐
master sheet (Drive snapshot) ─┼─ glamr_to_faire.R ─► FAIRe tables + ASV tables + edna2obis configs
config/darwin_core/*          ─┘                                │
                                                     run_edna2obis.sh (NOAA AOML edna2obis, pinned)
                                                                │
                                         dwca_GBIF.zip  (GBIF backbone names)  → GBIF
                                         dwca_WoRMS.zip (WoRMS LSIDs)          → OBIS
                                                                │
                                                     validate_dwca.R → validation_*.tsv, obis_readiness.tsv
```

## Why FAIRe + edna2obis

- **FAIRe** (FAIR eDNA, https://fair-edna.github.io) is the community metadata checklist for eDNA. It is built from Darwin Core, MIxS, and DNA-derived-data terms. The same FAIRe tables also feed:
  - GBIF's Metabarcoding Data Toolkit, through its FAIRe import
  - FAIRe2NCBI
  - FAIRe validators
- **edna2obis** (https://github.com/aomlomics/edna2obis, MIT) turns FAIRe tables into a DwC-A with:
  - Event core, Occurrence extension, the DNA derived data extension, eMoF, and EML
  - names matched to the GBIF backbone or WoRMS, with an audit spreadsheet (`taxa_mapping_INFO_<API>.xlsx`)

## Usage

```bash
# 1. FAIRe export (downloads a fresh sheet snapshot into the export's source/ dir)
singularity exec -B /nfs/turbo ~/r_microbiome/r_microbiome.sif \
  Rscript code/darwin_core/glamr_to_faire.R --project set_129

# 2. Build archives (GBIF + WoRMS) and validate
code/darwin_core/run_edna2obis.sh data/darwin_core/set_129_YYYYMMDD
```

Run `glamr_to_faire.R --help` for options:
- `--targets`
- `--organelle host|silva`
- `--include-controls`
- `--sheet`
- `--mapping`
- `--dataset-config`

## Configuration

| What | Where |
|---|---|
| Sample column → FAIRe / DwC / eMoF mapping | Master sheet tab `metadata_units_and_notes`, using columns `ciglr_fair_e`, `darwin_core_term`, `dwc_target` (`sample` / `emof` / `skip`), `emof_type_id`, and `emof_unit_id`. Until those columns are filled in, `config/darwin_core/metadata_mapping_draft.tsv` is used. |
| Dataset-level metadata (title, abstract, creators, license, funding) | `config/darwin_core/datasets/{set}.yaml`; start from `_template.yaml` |
| Taxonomy cleaning (placeholder names, informal clades) | `code/lib/amplicon_taxonomy_clean.R`, shared with the NCBI taxid mapping |
| edna2obis environment | `config/conda_yaml/edna2obis.yaml` → `~/.snakemake_conda/edna2obis` |
| edna2obis version | `EDNA2OBIS_TAG` in `run_edna2obis.sh` (checkout in `code/dependencies/edna2obis`) |
| Field-mapping overrides for edna2obis | Optional `config/darwin_core/data_mapper.yaml`, which replaces edna2obis's own `data_mapper.yaml` |

## Conventions

**IDs**
- `samp_name` is the biosample (`bios_N`).
- `lib_id` is the sequencing library (`samp_N`) and becomes the DwC `eventID`. Its parent event is the biosample.
- `seq_id` is the MD5 of the ASV sequence and is the last part of every `occurrenceID`. edna2obis fills `taxonID` with the matched GBIF key (GBIF archive), not `ASV:<md5>` as the GBIF DNA guide suggests; an override in `config/darwin_core/data_mapper.yaml` could change that.
- `occurrenceID` is `<project_id>:<assay>:<lib_id>_occ_<md5>`. It stays stable across re-exports as long as `project_id` (default `glamr-{set}`) never changes.

**Assays**
- Each DADA2 run is one assay, named by its target spec (e.g. `16S_rRNA_bac.355-774`).
- SILVA species calls on 16S assays are dropped by the converter (not via edna2obis `assays_to_skip_species_match`, which removes the last lineage element even when it is a genus).

**Taxonomy**
- `verbatimIdentification` is the cleaned lineage (deepest real name last); the `taxonomy` column keeps the raw lineage.
- ASVs with no usable name are still published. GBIF guidance is to publish all ASVs, and edna2obis assigns them "incertae sedis".
- With `--organelle host` (the default), 16S plastid and mitochondria ASVs are reported with their PR2 host (eukaryote) lineage.

**Controls**
- Samples flagged `is_blank_neg_control` or `is_mock_community_or_pos_control` get `samp_category` set to "negative control" or "positive control".
- edna2obis drops them from the occurrences unless `--include-controls` is used.

**Name matching**
- Only taxon names are sent to the GBIF and WoRMS APIs.
- `pygbif` is pinned to 0.6.5 until aomlomics/edna2obis#17 is fixed. Until then matching uses the legacy GBIF backbone rather than COL XR.
