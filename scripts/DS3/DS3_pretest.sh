#!/usr/bin/env bash
# DS_code64 DS3: diagnostic pretest only. No effect sizes, no manuscript claims.
set -uo pipefail
BASE=/mnt/e/2026all/2026paper/mypaper/DS_code64
MM="$HOME/micromamba/bin/micromamba"

mkdir -p "$BASE/DS3/results"
"$MM" run -n ds_code64 python "$BASE/DS3/scripts/DS3_pretest.py" \
  --base "$BASE" --reps 20 2>&1 | tee "$BASE/DS3/results/DS3_pretest.log"
echo "PRETEST_EXIT=${PIPESTATUS[0]}"
