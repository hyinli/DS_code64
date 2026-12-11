#!/usr/bin/env bash
# DS_code64 DS2: wrapper for genome index build.
set -uo pipefail

BASE="${DS_CODE64_ROOT:?set DS_CODE64_ROOT to DS_code64 project root}/DS2"
SCRIPTS="$BASE/scripts"
MM="$HOME/micromamba/bin/micromamba"

$MM run -n ds_code64 python "$SCRIPTS/DS2_build_index.py" \
  --ref-dir "$BASE/reference" \
  --index-root "$BASE/index" \
  --manifest "$BASE/index/index_manifest.csv" \
  --log-dir "$BASE/logs/index"
