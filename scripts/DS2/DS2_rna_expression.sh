#!/usr/bin/env bash
# DS_code64 DS2: gene-level RNA expression matrix (covariate only).
set -uo pipefail
BASE="${DS_CODE64_ROOT:?set DS_CODE64_ROOT to DS_code64 project root}/DS2"
SCRIPTS="$BASE/scripts"
MM="$HOME/micromamba/bin/micromamba"

$MM run -n ds_code64 python "$SCRIPTS/DS2_rna_expression.py" \
  --alignment-qc "$BASE/alignment/alignment_qc.csv" \
  --ref-dir "$BASE/reference" \
  --gtf-dir "$BASE/reference" \
  --matrix "$BASE/counts/rna_expression_matrix.csv" \
  --qc-report "$BASE/counts/rna_expression_qc.csv"
echo "EXIT=$?"
