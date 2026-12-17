#!/usr/bin/env bash
# Build Darwin Core Archives from a glamr_to_faire.R export with NOAA AOML's edna2obis.
#
# Usage: code/darwin_core/run_edna2obis.sh EXPORT_DIR [API ...]
#   EXPORT_DIR  output of code/darwin_core/glamr_to_faire.R (has edna2obis_config_<API>.yaml)
#   API         GBIF and/or WoRMS (default: both). GBIF-matched archive -> GBIF; WoRMS-matched -> OBIS.
#
# edna2obis is pinned (EDNA2OBIS_TAG) and cloned into code/dependencies/edna2obis on first use; it runs in the
# conda env built from config/conda_yaml/edna2obis.yaml (EDNA2OBIS_ENV). Name matching calls the GBIF and WoRMS
# web APIs (only taxon names are sent, no sample data).
#
# Each API gets its own working directory, because edna2obis reads config.yaml and data_mapper.yaml from the
# current directory. Outputs land in EXPORT_DIR/edna2obis_<API>/<run name>/, then a dwca_<API>.zip is assembled
# and code/darwin_core/validate_dwca.R is run on it.
set -euo pipefail

GLAMR_DIR="${GLAMR_DIR:-/nfs/turbo/lsa-kiledal/GLAMR}"
EDNA2OBIS_TAG="${EDNA2OBIS_TAG:-v4.0.0}"
EDNA2OBIS_DIR="${EDNA2OBIS_DIR:-$GLAMR_DIR/code/dependencies/edna2obis}"
EDNA2OBIS_ENV="${EDNA2OBIS_ENV:-$HOME/.snakemake_conda/edna2obis}"
R_SIF="${R_SIF:-$HOME/r_microbiome/r_microbiome.sif}"

export_dir="$(realpath "${1:?usage: run_edna2obis.sh EXPORT_DIR [GBIF] [WoRMS]}")"
shift
apis=("$@")
[[ ${#apis[@]} -eq 0 ]] && apis=(GBIF WoRMS)

# --- pinned edna2obis checkout ---------------------------------------------------------------------------------
if [[ ! -d "$EDNA2OBIS_DIR/.git" ]]; then
    git clone --quiet --branch "$EDNA2OBIS_TAG" --depth 1 https://github.com/aomlomics/edna2obis.git "$EDNA2OBIS_DIR"
fi
have_tag="$(git -C "$EDNA2OBIS_DIR" describe --tags --exact-match 2>/dev/null || echo unknown)"
if [[ "$have_tag" != "$EDNA2OBIS_TAG" ]]; then
    echo "ERROR: $EDNA2OBIS_DIR is at '$have_tag', expected $EDNA2OBIS_TAG" >&2
    exit 1
fi

# --- conda env ---------------------------------------------------------------------------------------------------
source "$HOME/miniconda3/etc/profile.d/conda.sh"
if [[ ! -d "$EDNA2OBIS_ENV" ]]; then
    conda env create -q -p "$EDNA2OBIS_ENV" -f "$GLAMR_DIR/config/conda_yaml/edna2obis.yaml"
fi
conda activate "$EDNA2OBIS_ENV"

for api in "${apis[@]}"; do
    cfg="$export_dir/edna2obis_config_${api}.yaml"
    [[ -f "$cfg" ]] || { echo "ERROR: $cfg not found" >&2; exit 1; }
    work="$export_dir/edna2obis_work_${api}"
    rm -rf "$work"
    mkdir -p "$work"
    for f in main.py taxamapper.py src data_mapper.yaml contacts.yaml; do
        ln -s "$EDNA2OBIS_DIR/$f" "$work/$f"
    done
    # GLAMR overrides of edna2obis's field mapping, if any (config/darwin_core/data_mapper.yaml)
    if [[ -f "$GLAMR_DIR/config/darwin_core/data_mapper.yaml" ]]; then
        ln -sf "$GLAMR_DIR/config/darwin_core/data_mapper.yaml" "$work/data_mapper.yaml"
    fi
    cp "$cfg" "$work/config.yaml"

    echo "== edna2obis ($api) -> $export_dir/edna2obis_${api}"
    (cd "$work" && python main.py) 2>&1 | tee "$export_dir/edna2obis_${api}.log"

    run_name="$(grep '^edna2obis_run_name:' "$cfg" | sed -E 's/^[^:]+: *//; s/["'"'"']//g')"
    out="$export_dir/edna2obis_${api}/$run_name"
    [[ -d "$out" ]] || { echo "ERROR: edna2obis produced no output in $out" >&2; exit 1; }

    # Assemble the archive: core + extensions + meta.xml + eml.xml as listed in meta.xml
    zip_tmp="$(mktemp -d)"
    cp "$out/meta.xml" "$zip_tmp/"
    [[ -f "$out/eml.xml" ]] && cp "$out/eml.xml" "$zip_tmp/"
    for f in $(grep -oE '<location>[^<]+</location>' "$out/meta.xml" | sed -E 's#</?location>##g'); do
        cp "$out/$f" "$zip_tmp/"
    done
    rm -f "$export_dir/dwca_${api}.zip"
    (cd "$zip_tmp" && zip -q -r "$export_dir/dwca_${api}.zip" .)
    rm -rf "$zip_tmp"
    echo "   archive: $export_dir/dwca_${api}.zip"
done

singularity exec -B /nfs/turbo "$R_SIF" Rscript "$GLAMR_DIR/code/darwin_core/validate_dwca.R" \
    --export-dir "$export_dir" --glamr-dir "$GLAMR_DIR"
