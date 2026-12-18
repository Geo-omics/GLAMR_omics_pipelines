#!/usr/bin/env bash
# Upload a staged GLAMR NCBI submission (made by stage_ncbi_submission.R) to NCBI.
#
# Modes:
#   preload  Upload read files (and optionally MAG FASTAs) to your personal Submission Portal preload
#            folder, then finish the submission in the web portal with the staged metadata sheets.
#   xml      UI-less submission: upload files + submission.xml + submit.ready to the group's
#            submit/Test or submit/Production folder, then poll for report.N.xml.
#   reports  Only fetch report.N.xml files for an earlier xml submission.
#
# Symlinked files are read through (curl -T / ascp follow links), so nothing is copied locally.
# Files already on the server with the same size are skipped, so interrupted uploads can be re-run.
#
# Usage:
#   ncbi_upload.sh STAGE_DIR --mode preload [--set reads|mags|all] [--method curl|ascp] [--folder NAME] [--jobs N] [--dry-run]
#   ncbi_upload.sh STAGE_DIR --mode xml --set reads|mags [--target test|production] [--folder NAME] [--wait] [--yes] [--dry-run]
#   ncbi_upload.sh STAGE_DIR --mode reports --set reads|mags [--target test|production] [--folder NAME]
#
# Settings come from ~/.ncbi_submission.env (override with NCBI_ENV_FILE); see
# config/ncbi_submission/ncbi_submission.env.example. Never commit that file.

set -euo pipefail

usage() { sed -n '2,24p' "$0" | sed 's/^# \{0,1\}//'; exit "${1:-0}"; }

[[ $# -lt 1 || "$1" == "-h" || "$1" == "--help" ]] && usage 0
STAGE_DIR=$(realpath "$1"); shift
MODE=""; SET="reads"; METHOD="curl"; TARGET="test"; FOLDER=""; JOBS=4; DRY=0; WAIT=0; YES=0
while [[ $# -gt 0 ]]; do
  case "$1" in
    --mode) MODE="$2"; shift 2 ;;
    --set) SET="$2"; shift 2 ;;
    --method) METHOD="$2"; shift 2 ;;
    --target) TARGET="$2"; shift 2 ;;
    --folder) FOLDER="$2"; shift 2 ;;
    --jobs) JOBS="$2"; shift 2 ;;
    --dry-run) DRY=1; shift ;;
    --wait) WAIT=1; shift ;;
    --yes) YES=1; shift ;;
    -h|--help) usage 0 ;;
    *) echo "Unknown option: $1" >&2; usage 1 ;;
  esac
done
[[ -d "$STAGE_DIR" ]] || { echo "No such staging directory: $STAGE_DIR" >&2; exit 1; }
[[ "$MODE" =~ ^(preload|xml|reports)$ ]] || { echo "--mode must be preload, xml, or reports" >&2; exit 1; }
[[ "$TARGET" =~ ^(test|production)$ ]] || { echo "--target must be test or production" >&2; exit 1; }
FOLDER=${FOLDER:-$(basename "$STAGE_DIR")}

ENV_FILE=${NCBI_ENV_FILE:-$HOME/.ncbi_submission.env}
if [[ -f "$ENV_FILE" ]]; then
  # shellcheck disable=SC1090
  set -a; source "$ENV_FILE"; set +a
fi
FTP_HOST=${NCBI_FTP_HOST:-ftp-private.ncbi.nlm.nih.gov}

need() { [[ -n "${!1:-}" ]] || { echo "Set $1 in $ENV_FILE (see config/ncbi_submission/ncbi_submission.env.example)" >&2; exit 1; }; }
log() { echo "[$(date +%H:%M:%S)] $*"; }

# ---- file lists -----------------------------------------------------------------------------------------------
list_files() {
  case "$1" in
    reads) find "$STAGE_DIR/sra/files" -mindepth 1 -maxdepth 1 \( -type l -o -type f \) 2>/dev/null | sort ;;
    mags)  find "$STAGE_DIR/mags/files" -mindepth 1 -maxdepth 1 \( -type l -o -type f \) 2>/dev/null | sort ;;
    all)   list_files reads; list_files mags ;;
  esac
}

# ---- curl FTP helpers -----------------------------------------------------------------------------------------
# remote listing "name<TAB>size" for a directory (empty if it doesn't exist yet)
remote_sizes() {
  local url="$1"
  curl -s --ssl --user "$CURL_USER" "$url/" 2>/dev/null | awk 'NF>=9 {print $NF"\t"$5}' || true
}

# upload files listed on stdin to an FTP directory URL, skipping same-size files already present
curl_upload() {
  local url="$1" listing=""
  [[ $DRY -eq 1 ]] || listing=$(remote_sizes "$url")
  local todo=() f name size rsize
  while read -r f; do
    name=$(basename "$f"); size=$(stat -L -c %s "$f")
    rsize=$(awk -F'\t' -v n="$name" '$1==n {print $2}' <<<"$listing")
    if [[ "$rsize" == "$size" ]]; then continue; fi
    todo+=("$f")
  done
  log "${#todo[@]} files to upload to $url (others already present)"
  [[ ${#todo[@]} -eq 0 ]] && return 0
  if [[ $DRY -eq 1 ]]; then printf '  would upload %s\n' "${todo[@]}"; return 0; fi
  export CURL_USER url
  printf '%s\0' "${todo[@]}" | xargs -0 -P "$JOBS" -I{} \
    bash -c 'curl -sS --ssl --retry 5 --retry-delay 30 --ftp-create-dirs --user "$CURL_USER" -T "$1" "$url/$(basename "$1")" && echo "  uploaded $(basename "$1")"' _ {}
}

ascp_bin() {
  if command -v ascp >/dev/null; then command -v ascp; return; fi
  # aspera-connect is part of the kingfisher conda env used by the GLAMR Snakefile
  find /nfs/turbo/lsa-kiledal/GLAMR/.snakemake/conda -maxdepth 3 -path '*/bin/ascp' 2>/dev/null | head -1
}

# ---- preload --------------------------------------------------------------------------------------------------
if [[ "$MODE" == "preload" ]]; then
  need NCBI_PRELOAD_DIR
  mapfile -t FILES < <(list_files "$SET")
  [[ ${#FILES[@]} -gt 0 ]] || { echo "No files staged for --set $SET" >&2; exit 1; }
  log "Preloading ${#FILES[@]} files ($SET) to $NCBI_PRELOAD_DIR/$FOLDER via $METHOD"
  if [[ "$METHOD" == "ascp" ]]; then
    need NCBI_ASPERA_KEY
    ASCP=$(ascp_bin); [[ -n "$ASCP" ]] || { echo "ascp not found" >&2; exit 1; }
    LIST=$(mktemp); printf '%s\n' "${FILES[@]}" > "$LIST"
    CMD=("$ASCP" -i "${NCBI_ASPERA_KEY/#\~/$HOME}" -QT -l "${NCBI_ASPERA_RATE:-300m}" -k1 -d
         --symbolic-links=follow --file-list="$LIST"
         "subasp@upload.ncbi.nlm.nih.gov:${NCBI_PRELOAD_DIR}/${FOLDER}")
    if [[ $DRY -eq 1 ]]; then echo "${CMD[*]}"; else "${CMD[@]}"; fi
    rm -f "$LIST"
  else
    need NCBI_FTP_USER; need NCBI_FTP_PASS
    CURL_USER="$NCBI_FTP_USER:$NCBI_FTP_PASS"
    printf '%s\n' "${FILES[@]}" | curl_upload "ftp://$FTP_HOST/$NCBI_PRELOAD_DIR/$FOLDER"
  fi
  log "Done. In the Submission Portal choose preload folder '$FOLDER' and upload the metadata sheets from $STAGE_DIR."
  exit 0
fi

# ---- xml / reports --------------------------------------------------------------------------------------------
[[ "$SET" =~ ^(reads|mags)$ ]] || { echo "--set must be reads or mags for xml mode" >&2; exit 1; }
need NCBI_XML_FTP_USER; need NCBI_XML_FTP_PASS
CURL_USER="$NCBI_XML_FTP_USER:$NCBI_XML_FTP_PASS"
TDIR=$([[ "$TARGET" == "production" ]] && echo Production || echo Test)
URL="ftp://$FTP_HOST/${NCBI_XML_ROOT:-submit}/$TDIR/$FOLDER-$SET"
XML_DIR="$STAGE_DIR/xml/$SET"
REPORT_DIR="$XML_DIR/reports/$TARGET"
mkdir -p "$REPORT_DIR"

fetch_reports() {
  local names
  names=$(curl -s --ssl --user "$CURL_USER" --list-only "$URL/" 2>/dev/null | grep -E '^report\.[0-9]+\.xml$' || true)
  for n in $names; do curl -s --ssl --user "$CURL_USER" -o "$REPORT_DIR/$n" "$URL/$n"; done
  local latest
  latest=$(ls "$REPORT_DIR"/report.*.xml 2>/dev/null | sort -V | tail -1 || true)
  if [[ -n "$latest" ]]; then
    local status
    status=$(grep -o 'SubmissionStatus[^>]*status="[^"]*"' "$latest" | grep -o 'status="[^"]*"' | head -1 || true)
    log "Latest report: $latest $status"
    echo "$status"
  else
    log "No reports yet at $URL"
  fi
}

if [[ "$MODE" == "reports" ]]; then fetch_reports >/dev/null; exit 0; fi

[[ -f "$XML_DIR/submission.xml" ]] || { echo "Missing $XML_DIR/submission.xml; re-run staging with --xml" >&2; exit 1; }
if grep -q 'CONTACT_EMAIL_NOT_SET\|FIRST_NOT_SET' "$XML_DIR/submission.xml"; then
  echo "submission.xml has placeholder contact details; set NCBI_CONTACT_* in $ENV_FILE and re-run staging" >&2; exit 1
fi
if [[ "$TARGET" == "production" && $YES -eq 0 && $DRY -eq 0 ]]; then
  read -r -p "Submit $XML_DIR/submission.xml to NCBI PRODUCTION ($URL)? Type 'yes': " ans
  [[ "$ans" == "yes" ]] || { echo "Aborted"; exit 1; }
fi

log "Uploading $(wc -l < "$XML_DIR/upload_files.txt") data files to $URL"
curl_upload "$URL" < "$XML_DIR/upload_files.txt"
if [[ $DRY -eq 1 ]]; then log "dry run: would upload submission.xml and submit.ready"; exit 0; fi
curl -sS --ssl --user "$CURL_USER" -T "$XML_DIR/submission.xml" "$URL/submission.xml"
: > "$XML_DIR/submit.ready"
curl -sS --ssl --user "$CURL_USER" -T "$XML_DIR/submit.ready" "$URL/submit.ready"
log "submit.ready uploaded; NCBI scans the folder periodically and writes report.N.xml"

if [[ $WAIT -eq 1 ]]; then
  while true; do
    sleep 300
    st=$(fetch_reports | tail -1)
    if [[ "$st" =~ processed-ok|processed-error|failed ]]; then log "Final status: $st"; break; fi
  done
else
  log "Fetch reports later with: $0 $STAGE_DIR --mode reports --set $SET --target $TARGET --folder $FOLDER"
fi
