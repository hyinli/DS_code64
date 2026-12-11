#!/usr/bin/env bash
# DS_code64 DS2: re-trim human Ribo R1 with explicit small-RNA adapter,
# then re-align and re-estimate P-site offsets. No re-download.
set -euo pipefail

BASE="${DS_CODE64_ROOT:?set DS_CODE64_ROOT to DS_code64 project root}/DS2"
SCRIPTS="$BASE/scripts"
MM="$HOME/micromamba/bin/micromamba"
# Confirmed from read 3' ends: TGGAATTCTCGGGTGCCAAGGAACTCCAGT...
ADAPTER="TGGAATTCTCGGGTGCCAAGGAACTCCAGT"

for RUN in SRR32117086 SRR32117087; do
  CLEAN_DIR="$BASE/clean/Homo_sapiens/GSE286389/Ribo/$RUN"
  $MM run -n ds_code64 fastp \
    -i "$BASE/raw/Homo_sapiens/GSE286389/Ribo/${RUN}_0_${RUN}_1.fastq.gz" \
    -o "$CLEAN_DIR/$RUN.fastq.gz" \
    --adapter_sequence "$ADAPTER" \
    --qualified_quality_phred 20 --unqualified_percent_limit 30 \
    --length_required 15 --n_base_limit 5 --thread 4 \
    --json "$CLEAN_DIR/$RUN.fastp.json" --html "$CLEAN_DIR/$RUN.fastp.html" \
    > "$BASE/logs/preprocess/fastp_${RUN}_retrim.log" 2>&1
  echo "RETRIM_OK $RUN"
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

  # Remove the failed BAM/BAI so the aligner rebuilds from retrimmed FASTQ.
  OUT="$BASE/alignment/human/GSE286389/Ribo/$RUN"
  rm -f "$OUT/$RUN.filtered.bam" "$OUT/$RUN.filtered.bam.bai"
  $MM run -n ds_code64 python - "$RUN" "$CLEAN_DIR/$RUN.fastq.gz" "$BASE" <<'PY'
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

# Refresh the two alignment rows in the master table with the new QC,
# then re-estimate P-site offsets.
$MM run -n ds_code64 python "$SCRIPTS/DS2_refresh_human_alignment.py"
bash "$SCRIPTS/DS2_p_site_offset.sh" 2>&1 | tee "$BASE/logs/DS2_p_site_offset_final.log"
echo "EXIT=${PIPESTATUS[0]}"
