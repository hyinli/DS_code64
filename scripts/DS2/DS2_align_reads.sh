#!/usr/bin/env bash
# DS_code64 DS2: wrapper for genome alignment with MAPQ filtering.
set -uo pipefail

BASE="${DS_CODE64_ROOT:?set DS_CODE64_ROOT to DS_code64 project root}/DS2"
SCRIPTS="$BASE/scripts"
MM="$HOME/micromamba/bin/micromamba"

$MM run -n ds_code64 python "$SCRIPTS/DS2_align_reads.py" \
  --clean-manifest "$BASE/clean/clean_manifest.csv" \
  --qc-report "$BASE/alignment/alignment_qc.csv" \
  --index-root "$BASE/index" \
  --align-root "$BASE/alignment" \
  --log-dir "$BASE/logs/alignment"
