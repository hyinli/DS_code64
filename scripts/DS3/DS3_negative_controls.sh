#!/usr/bin/env bash
# DS3 preregistered negative controls A/B/C/D.
set -uo pipefail
BASE="${DS_CODE64_ROOT:?set DS_CODE64_ROOT to DS_code64 project root}"
MM="$HOME/micromamba/bin/micromamba"

"$MM" run -n ds_code64 python "$BASE/DS3/scripts/DS3_negative_controls.py" \
  --base "$BASE" --reps "${1:-200}" 2>&1 | tee "$BASE/DS3/results/DS3_negative_controls.log"
echo "CONTROL_EXIT=${PIPESTATUS[0]}"
