#!/usr/bin/env bash
# DS_code64 DS2: wrapper for P-site offset estimation.
set -uo pipefail

BASE="${DS_CODE64_ROOT:?set DS_CODE64_ROOT to DS_code64 project root}/DS2"
SCRIPTS="$BASE/scripts"
MM="$HOME/micromamba/bin/micromamba"

$MM run -n ds_code64 python "$SCRIPTS/DS2_p_site_offset.py" \
  --alignment-qc "$BASE/alignment/alignment_qc.csv" \
  --align-root "$BASE/alignment" \
  --ref-dir "$BASE/reference" \
  --gtf-dir "$BASE/reference" \
  --out-dir "$BASE/psite/metagene" \
  --offset-table "$BASE/psite/psite_offsets.csv" \
  --dataset-table "$BASE/psite/psite_dataset_offsets.csv"
