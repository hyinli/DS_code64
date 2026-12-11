#!/usr/bin/env bash
# DS_code64 DS2: per-codon P-site count matrix (counts only, no modelling).
set -uo pipefail
BASE="${DS_CODE64_ROOT:?set DS_CODE64_ROOT to DS_code64 project root}/DS2"
SCRIPTS="$BASE/scripts"
MM="$HOME/micromamba/bin/micromamba"

$MM run -n ds_code64 python "$SCRIPTS/DS2_codon_counts.py" \
  --dataset-table "$BASE/psite/psite_dataset_offsets.csv" \
  --offset-table "$BASE/psite/psite_offsets.csv" \
  --alignment-qc "$BASE/alignment/alignment_qc.csv" \
  --ref-dir "$BASE/reference" \
  --gtf-dir "$BASE/reference" \
  --count-table "$BASE/counts/per_codon_psite_counts.csv" \
  --qc-report "$BASE/counts/codon_count_qc.csv" \
  --sparsity-report "$BASE/counts/pair_sparsity.csv"
echo "EXIT=$?"
