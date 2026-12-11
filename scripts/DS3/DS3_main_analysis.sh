#!/usr/bin/env bash
# DS3 main analysis: additive vs interaction, structure- and position-adjusted.
set -uo pipefail
BASE="${DS_CODE64_ROOT:?set DS_CODE64_ROOT to DS_code64 project root}"
MM="$HOME/micromamba/bin/micromamba"

"$MM" run -n ds_code64 python "$BASE/DS3/scripts/DS3_main_analysis.py" \
  --base "$BASE" 2>&1 | tee "$BASE/DS3/results/DS3_main_analysis.log"
echo "MAIN_ANALYSIS_EXIT=${PIPESTATUS[0]}"
