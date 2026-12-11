#!/usr/bin/env bash
# DS3 prerequisite 1: explicit zero-count expansion over frozen CDS set.
set -uo pipefail
BASE="${DS_CODE64_ROOT:?set DS_CODE64_ROOT to DS_code64 project root}"
MM="$HOME/micromamba/bin/micromamba"

"$MM" run -n ds_code64 python "$BASE/DS3/scripts/DS3_build_full_counts.py" \
  --base "$BASE" 2>&1 | tee "$BASE/DS3/results/DS3_build_full_counts.log"
echo "BUILD_FULL_COUNTS_EXIT=${PIPESTATUS[0]}"
