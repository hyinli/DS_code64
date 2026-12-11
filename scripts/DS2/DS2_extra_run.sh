#!/usr/bin/env bash
# DS_code64 DS2: add two independent GSEs (yeast GSE270790, ecoli GSE276379).
# All outputs go to DS2_extra/; existing DS2 results are untouched.
set -euo pipefail
BASE="${DS_CODE64_ROOT:?set DS_CODE64_ROOT to DS_code64 project root}/DS2"
EXTRA="$BASE/../DS2_extra"
SCRIPTS="$BASE/scripts"
MM="$HOME/micromamba/bin/micromamba"
MANIFEST="$SCRIPTS/DS2_extra_manifest.csv"
mkdir -p "$EXTRA"/{raw,clean,alignment,psite,counts,logs}

echo "=== STEP 1: DOWNLOAD ==="
$MM run -n ds_code64 python "$SCRIPTS/DS2_download_parallel.py" \
  --manifest "$MANIFEST" --raw-root "$EXTRA/raw" \
  --checksum-report "$EXTRA/download_checksum.csv" \
  --log-dir "$EXTRA/logs/download" --workers 16
echo "DOWNLOAD_EXIT=$?"

echo "=== STEP 2: PREPROCESS ==="
$MM run -n ds_code64 python "$SCRIPTS/DS2_preprocess_reads.py" \
  --manifest "$MANIFEST" --checksum-report "$EXTRA/download_checksum.csv" \
  --raw-root "$EXTRA/raw" --clean-root "$EXTRA/clean" \
  --qc-report "$EXTRA/clean/preprocess_qc.csv" \
  --clean-manifest "$EXTRA/clean/clean_manifest.csv" \
  --log-dir "$EXTRA/logs/preprocess"
echo "PREPROCESS_EXIT=$?"

echo "=== STEP 3: ALIGN ==="
$MM run -n ds_code64 python "$SCRIPTS/DS2_align_reads.py" \
  --clean-manifest "$EXTRA/clean/clean_manifest.csv" \
  --qc-report "$EXTRA/alignment/alignment_qc.csv" \
  --index-root "$BASE/index" --align-root "$EXTRA/alignment" \
  --log-dir "$EXTRA/logs/alignment"
echo "ALIGN_EXIT=$?"

echo "=== STEP 4: P-SITE OFFSET ==="
$MM run -n ds_code64 python "$SCRIPTS/DS2_p_site_offset.py" \
  --alignment-qc "$EXTRA/alignment/alignment_qc.csv" \
  --align-root "$EXTRA/alignment" \
  --ref-dir "$BASE/reference" --gtf-dir "$BASE/reference" \
  --out-dir "$EXTRA/psite/metagene" \
  --offset-table "$EXTRA/psite/psite_offsets.csv" \
  --dataset-table "$EXTRA/psite/psite_dataset_offsets.csv"
echo "PSITE_EXIT=$?"

echo "=== STEP 5: CODON COUNTS ==="
$MM run -n ds_code64 python "$SCRIPTS/DS2_codon_counts.py" \
  --dataset-table "$EXTRA/psite/psite_dataset_offsets.csv" \
  --offset-table "$EXTRA/psite/psite_offsets.csv" \
  --alignment-qc "$EXTRA/alignment/alignment_qc.csv" \
  --ref-dir "$BASE/reference" --gtf-dir "$BASE/reference" \
  --count-table "$EXTRA/counts/per_codon_psite_counts.csv" \
  --qc-report "$EXTRA/counts/codon_count_qc.csv" \
  --sparsity-report "$EXTRA/counts/pair_sparsity.csv"
echo "COUNT_EXIT=$?"
