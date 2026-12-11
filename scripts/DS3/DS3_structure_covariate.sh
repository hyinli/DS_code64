#!/usr/bin/env bash
# DS3 prerequisite 2: RNAplfold per-codon single-strand probability.
# Usage: bash DS3_structure_covariate.sh ecoli [limit]
set -uo pipefail
BASE="${DS_CODE64_ROOT:?set DS_CODE64_ROOT to DS_code64 project root}"
MM="$HOME/micromamba/bin/micromamba"
SP="${1:?species required: ecoli|yeast|human}"
LIMIT="${2:-0}"

"$MM" run -n ds_code64 python "$BASE/DS3/scripts/DS3_structure_covariate.py" \
  --base "$BASE" --species "$SP" --limit "$LIMIT" --workers 8 \
  2>&1 | tee "$BASE/DS3/results/structure_${SP}.log"
echo "STRUCTURE_EXIT_${SP}=${PIPESTATUS[0]}"
