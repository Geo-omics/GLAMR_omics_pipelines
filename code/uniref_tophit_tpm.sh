#!/usr/bin/env bash
# Calculate per-UniRef100 TPM and RPKM from an mmseqs easy-taxonomy
# *_tophit_report, using UniRef100 lengths from the mmseqs DB index.
#
# Reproduces code/postgres_scripts/tpm.R + code/write_TPM_files.R without
# Postgres. Output columns (read by mibios ReadAbundanceLoader.tpm_spec):
#   sample  uniref100_id  num_seqs_aligned  tpm  rpkm
#
# Usage: uniref_tophit_tpm.sh <tophit_report> <lengths.parquet> <sample> <out.tsv> [threads] [mem_mb]
set -euo pipefail

if [[ $# -lt 4 ]]; then
    echo "Usage: $0 <tophit_report> <lengths.parquet> <sample> <out.tsv> [threads] [mem_mb]" >&2
    exit 1
fi

TOPHIT=$1
LENGTHS=$2
SAMPLE=$3
OUT=$4
THREADS=${5:-4}
MEM_MB=${6:-8000}

[[ -s "$TOPHIT" ]]  || { echo "ERROR: missing or empty tophit report: $TOPHIT" >&2; exit 1; }
[[ -s "$LENGTHS" ]] || { echo "ERROR: missing UniRef100 lengths: $LENGTHS" >&2; exit 1; }

# Leave headroom below the job's memory for the CLI itself
DUCK_MEM_MB=$(( MEM_MB * 8 / 10 ))
TMP_OUT="${OUT}.tmp"
rm -f "$TMP_OUT"

echo "[tpm] $(date -Is) sample=$SAMPLE threads=$THREADS mem=${DUCK_MEM_MB}MB"

duckdb -c "
SET threads = ${THREADS};
SET memory_limit = '${DUCK_MEM_MB}MB';
SET preserve_insertion_order = false;

-- mmseqs tophit_report: no header, 9 tab-separated columns
CREATE TEMP TABLE hits AS
SELECT DISTINCT target, num_seqs_aligned
FROM read_csv('${TOPHIT}',
    header = false, delim = '\t', quote = '', escape = '',
    columns = {
        'target': 'VARCHAR',
        'num_seqs_aligned': 'BIGINT',
        'unique_coverage_of_target': 'DOUBLE',
        'target_coverage': 'DOUBLE',
        'average_seq_identity': 'DOUBLE',
        'taxonomy': 'BIGINT',
        'rank': 'VARCHAR',
        'tax_name': 'VARCHAR',
        'lineage': 'VARCHAR'
    });

CREATE TEMP TABLE joined AS
SELECT h.target, h.num_seqs_aligned, l.length
FROM hits h
LEFT JOIN read_parquet('${LENGTHS}') l USING (target);

-- Fail rather than silently writing NA abundances
SELECT CASE WHEN n_missing > 0
            THEN error(n_missing || ' targets have no UniRef100 length, e.g. ' || example)
       END
FROM (SELECT count(*) AS n_missing, any_value(target) AS example
      FROM joined WHERE length IS NULL);

COPY (
    SELECT
        '${SAMPLE}' AS sample,
        replace(target, 'UniRef100_', '') AS uniref100_id,
        num_seqs_aligned,
        1e6 * (num_seqs_aligned::DOUBLE / length)
            / sum(num_seqs_aligned::DOUBLE / length) OVER () AS tpm,
        (num_seqs_aligned * 1e9)
            / (sum(num_seqs_aligned) OVER () * length) AS rpkm
    FROM joined
    ORDER BY tpm DESC
) TO '${TMP_OUT}' (FORMAT csv, DELIMITER '\t', HEADER true);
"

mv "$TMP_OUT" "$OUT"
echo "[tpm] $(date -Is) wrote $(( $(wc -l < "$OUT") - 1 )) rows to $OUT"
