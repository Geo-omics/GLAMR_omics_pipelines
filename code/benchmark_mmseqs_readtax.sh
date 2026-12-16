#!/usr/bin/env bash
# Benchmark MMseqs2 easy-taxonomy read-classification parameters for speed vs sensitivity.
#
# Runs a set of parameter configs against a subsample of one sample's reads and
# reports, per config: wall time, fraction of reads classified, rank resolution,
# mean %identity of top hits, and taxonomic agreement with a chosen baseline.
#
# All test data and outputs are written under --outdir (default: a scratch path),
# never into data/omics sample folders.
#
# Usage:
#   code/benchmark_mmseqs_readtax.sh \
#       --sample samp_4418 \
#       --reads-n 100000 \
#       --outdir /scratch/$USER/mmseqs_param_bench \
#       --db data/reference/mmseqs2/uniref100 \
#       --threads 30 --mem-gb 150
#
# Then summarise with:  code/summarize_mmseqs_readtax_bench.R <outdir>

set -euo pipefail

SAMPLE=samp_4418
READS_N=100000                 # read PAIRS to subsample; keep small, cost scales with this
OUTDIR=/scratch/$USER/mmseqs_param_bench
DB=data/reference/mmseqs2/uniref100
THREADS=$(nproc)
MEM_GB=$(( $(awk '/MemTotal/{print $2}' /proc/meminfo) / 1024 / 1024 * 8 / 10 ))
CONFIGS=""
MMSEQS=mmseqs

while [[ $# -gt 0 ]]; do
  case "$1" in
    --sample)   SAMPLE=$2; shift 2 ;;
    --reads-n)  READS_N=$2; shift 2 ;;
    --outdir)   OUTDIR=$2; shift 2 ;;
    --db)       DB=$2; shift 2 ;;
    --threads)  THREADS=$2; shift 2 ;;
    --mem-gb)   MEM_GB=$2; shift 2 ;;
    --configs)  CONFIGS=$2; shift 2 ;;
    --mmseqs)   MMSEQS=$2; shift 2 ;;
    *) echo "unknown arg: $1" >&2; exit 1 ;;
  esac
done

FWD=data/omics/metagenomes/$SAMPLE/reads/decon_fwd_reads_fastp.fastq.gz
REV=data/omics/metagenomes/$SAMPLE/reads/decon_rev_reads_fastp.fastq.gz
[[ -f $FWD && -f $REV ]] || { echo "missing reads for $SAMPLE" >&2; exit 1; }

mkdir -p "$OUTDIR"/{reads,results,logs}
SUB_FWD=$OUTDIR/reads/${SAMPLE}_sub_R1.fastq.gz
SUB_REV=$OUTDIR/reads/${SAMPLE}_sub_R2.fastq.gz

# ---- subsample reads (head of file: fast, and fine for relative comparisons) ----
if [[ ! -s $SUB_FWD ]]; then
  echo "[bench] subsampling ${READS_N} read pairs from $SAMPLE"
  zcat "$FWD" | head -n $((READS_N * 4)) | gzip -1 > "$SUB_FWD"
  zcat "$REV" | head -n $((READS_N * 4)) | gzip -1 > "$SUB_REV"
fi

# ---- config table: name <TAB> mmseqs flags ----
# 'baseline' MUST be first; it is the reference for agreement metrics.
CONFIG_FILE=$OUTDIR/configs.tsv
if [[ -n $CONFIGS ]]; then
  cp "$CONFIGS" "$CONFIG_FILE"
elif [[ ! -s $CONFIG_FILE ]]; then
  cat > "$CONFIG_FILE" <<'EOF'
baseline	-s 4 --orf-filter 1 --orf-filter-s 3.5 --max-seqs 300 --lca-mode 3
orffilt2	-s 4 --orf-filter 1 --orf-filter-s 2 --max-seqs 300 --lca-mode 3
s3_id35	-s 3 --orf-filter 1 --orf-filter-s 2 --max-seqs 100 --lca-mode 3 --min-seq-id 0.35
s25_id35	-s 2.5 --orf-filter 1 --orf-filter-s 2 --max-seqs 100 --lca-mode 3 --min-seq-id 0.35
s2_id35	-s 2 --orf-filter 1 --orf-filter-s 2 --max-seqs 100 --lca-mode 3 --min-seq-id 0.35
s1_id35	-s 1 --orf-filter 1 --orf-filter-s 2 --max-seqs 100 --lca-mode 3 --min-seq-id 0.35
nofilt_s25	-s 2.5 --orf-filter 0 --max-seqs 100 --lca-mode 3 --min-seq-id 0.35
nofilt_s2	-s 2 --orf-filter 0 --max-seqs 100 --lca-mode 3 --min-seq-id 0.35
nofilt_s15	-s 1.5 --orf-filter 0 --max-seqs 100 --lca-mode 3 --min-seq-id 0.35
s2_ungapped	-s 2 --prefilter-mode 1 --orf-filter 1 --orf-filter-s 2 --max-seqs 100 --lca-mode 3 --min-seq-id 0.35
s2_tophit	-s 2 --orf-filter 1 --orf-filter-s 2 --max-seqs 100 --lca-mode 4 --min-seq-id 0.35
EOF
fi

echo "[bench] db=$DB threads=$THREADS mem=${MEM_GB}G outdir=$OUTDIR"
echo "[bench] configs:"; cat "$CONFIG_FILE"

TIMING=$OUTDIR/timings.tsv
[[ -s $TIMING ]] || printf "config\twall_s\tmax_rss_kb\tflags\n" > "$TIMING"

while IFS=$'\t' read -r NAME FLAGS; do
  [[ -z "${NAME:-}" || "$NAME" == \#* ]] && continue
  PREFIX=$OUTDIR/results/$NAME
  if [[ -s ${PREFIX}_lca.tsv ]]; then
    echo "[bench] $NAME already done, skipping"; continue
  fi

  TMP=$OUTDIR/tmp_$NAME
  rm -rf "$TMP"; mkdir -p "$TMP"

  echo "[bench] === $NAME : $FLAGS ==="
  /usr/bin/time -f "%e\t%M" -o "$OUTDIR/logs/$NAME.time" \
    $MMSEQS easy-taxonomy \
      "$SUB_FWD" "$SUB_REV" \
      "$DB" \
      "$PREFIX" \
      "$TMP" \
      $FLAGS \
      --tax-lineage 1 \
      --threads "$THREADS" \
      --split-memory-limit "${MEM_GB}G" \
      > "$OUTDIR/logs/$NAME.log" 2>&1 || { echo "[bench] $NAME FAILED (see logs/$NAME.log)"; rm -rf "$TMP"; continue; }

  read -r WALL RSS < "$OUTDIR/logs/$NAME.time"
  printf "%s\t%s\t%s\t%s\n" "$NAME" "$WALL" "$RSS" "$FLAGS" >> "$TIMING"
  echo "[bench] $NAME done in ${WALL}s"
  rm -rf "$TMP"
done < "$CONFIG_FILE"

echo "[bench] timings:"; column -t -s$'\t' "$TIMING"
echo "[bench] summarise with: code/summarize_mmseqs_readtax_bench.R $OUTDIR"
