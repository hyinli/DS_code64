#!/usr/bin/env bash
# DS_code64 DS2: wrapper for controlled FASTQ download with MD5 verification.
set -euo pipefail

BASE=/mnt/e/2026all/2026paper/mypaper/DS_code64/DS2
SCRIPTS="$BASE/scripts"
MM="$HOME/micromamba/bin/micromamba"

$MM run -n ds_code64 python "$SCRIPTS/DS2_download_selected.py" \
  --manifest "$BASE/download/download_manifest.csv" \
  --raw-root "$BASE/raw" \
  --checksum-report "$BASE/download/checksum_report.csv" \
  --log-dir "$BASE/logs/download"
