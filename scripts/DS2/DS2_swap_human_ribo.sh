#!/usr/bin/env bash
# DS_code64 DS2: replace mislabeled human mRNA-half-life runs with true
# Ribo-seq runs SRR32117086/87. Only R1 is used (footprint 5' end).
set -euo pipefail

BASE="${DS_CODE64_ROOT:?set DS_CODE64_ROOT to DS_code64 project root}/DS2"
SCRIPTS="$BASE/scripts"
MM="$HOME/micromamba/bin/micromamba"

# 1. Download true Ribo runs (16-connection Range, MD5 verified).
$MM run -n ds_code64 python "$SCRIPTS/DS2_fetch_human_ribo.py"

# 2. fastp single-end: R1 footprint with adapter trimmed.
for RUN in SRR32117086 SRR32117087; do
  if [ "$RUN" = "SRR32117086" ]; then IDX=086; else IDX=087; fi
  RAW="$BASE/raw/Homo_sapiens/GSE286389/Ribo/${RUN}_0_${RUN}_1.fastq.gz"
  CLEAN_DIR="$BASE/clean/Homo_sapiens/GSE286389/Ribo/$RUN"
  mkdir -p "$CLEAN_DIR" "$BASE/logs/preprocess"
  $MM run -n ds_code64 fastp -i "$RAW" -o "$CLEAN_DIR/$RUN.fastq.gz" \
    --qualified_quality_phred 20 --unqualified_percent_limit 30 \
    --length_required 15 --n_base_limit 5 --thread 4 \
    --json "$CLEAN_DIR/$RUN.fastp.json" --html "$CLEAN_DIR/$RUN.fastp.html" \
    > "$BASE/logs/preprocess/fastp_$RUN.log" 2>&1
  echo "FASTP_OK $RUN"
  $MM run -n ds_code64 python - "$CLEAN_DIR/$RUN.fastq.gz" <<'PY'
import gzip, sys
from collections import Counter
c = Counter()
with gzip.open(sys.argv[1], "rt") as fh:
    for i, line in enumerate(fh):
        if i % 4 == 1:
            c[len(line.rstrip())] += 1
            if sum(c.values()) >= 20000:
                break
print("LENGTH_SAMPLE " + " ".join(f"{k}:{v}" for k, v in sorted(c.items())), flush=True)
PY
done

# 3. Mark the two mislabeled runs as EXCLUDED (history preserved).
$MM run -n ds_code64 python "$SCRIPTS/DS2_swap_human_tables.py"

# 4. Build a one-run-at-a-time clean manifest and align each.
for RUN in SRR32117086 SRR32117087; do
  CLEAN="$BASE/clean/Homo_sapiens/GSE286389/Ribo/$RUN/$RUN.fastq.gz"
  $MM run -n ds_code64 python - "$RUN" "$CLEAN" "$BASE" <<'PY'
import csv, sys
from pathlib import Path
run, clean, base = sys.argv[1], sys.argv[2], Path(sys.argv[3])
row = {
    "Species": "Homo sapiens", "Dataset_ID": "GSE286389", "GSE": "GSE286389",
    "Role": "Ribo", "Run": run, "Library_Layout": "SINGLE",
    "Condition_Hint": f"Ribo_{'KD' if run.endswith('086') else 'CTL'} (GEO Ribo-Seq)",
    "Clean_R1": clean, "Clean_R2": "",
}
p = base / "clean/clean_manifest_add.csv"
with p.open("w", encoding="utf-8", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=list(row)); w.writeheader(); w.writerow(row)
PY
  $MM run -n ds_code64 python "$SCRIPTS/DS2_align_reads.py" \
    --clean-manifest "$BASE/clean/clean_manifest_add.csv" \
    --qc-report "$BASE/alignment/alignment_qc_add_${RUN}.csv" \
    --index-root "$BASE/index" \
    --align-root "$BASE/alignment" \
    --log-dir "$BASE/logs/alignment"
done

# 5. Append new runs into the master tables, then re-estimate offsets.
$MM run -n ds_code64 python "$SCRIPTS/DS2_merge_human_ribo.py"
bash "$SCRIPTS/DS2_p_site_offset.sh" 2>&1 | tee "$BASE/logs/DS2_p_site_offset_final.log"
echo "EXIT=${PIPESTATUS[0]}"
