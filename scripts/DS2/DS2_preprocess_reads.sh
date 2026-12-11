#!/usr/bin/env bash
# DS_code64 DS2: wrapper for fixed-parameter fastp preprocessing.
set -uo pipefail

BASE="${DS_CODE64_ROOT:?set DS_CODE64_ROOT to DS_code64 project root}/DS2"
SCRIPTS="$BASE/scripts"
MM="$HOME/micromamba/bin/micromamba"

$MM run -n ds_code64 python "$SCRIPTS/DS2_preprocess_reads.py" \
  --manifest "$BASE/download/download_manifest.csv" \
  --checksum-report "$BASE/download/checksum_report.csv" \
  --raw-root "$BASE/raw" \
  --clean-root "$BASE/clean" \
  --qc-report "$BASE/clean/preprocess_qc.csv" \
  --clean-manifest "$BASE/clean/clean_manifest.csv" \
  --log-dir "$BASE/logs/preprocess"
