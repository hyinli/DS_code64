#!/usr/bin/env bash
# DS_code64 DS2: add one matching yeast Ribo run (SRR29031432, GSE267513).
# Rationale: GSE267513 already aligns at 47.47% to the frozen R64 reference;
# this run is the same study's WT+NAA replicate 3, giving yeast a second
# usable Ribo sample without re-doing the validated download/align chain.
set -euo pipefail

BASE="${DS_CODE64_ROOT:?set DS_CODE64_ROOT to DS_code64 project root}/DS2"
SCRIPTS="$BASE/scripts"
MM="$HOME/micromamba/bin/micromamba"
RUN=SRR29031432
GSE=GSE267513
URL="https://ftp.sra.ebi.ac.uk/vol1/fastq/SRR290/032/SRR29031432/SRR29031432.fastq.gz"
MD5_EXPECT="6eb51c1b951e3ea4bba6538a05fb2c79"
RAW="$BASE/raw/Saccharomyces_cerevisiae/$GSE/Ribo/${RUN}_0_${RUN}.fastq.gz"
CLEAN_DIR="$BASE/clean/Saccharomyces_cerevisiae/$GSE/Ribo/$RUN"
CLEAN="$CLEAN_DIR/$RUN.fastq.gz"
ALIGN_DIR="$BASE/alignment/yeast/$GSE/Ribo/$RUN"

mkdir -p "$(dirname "$RAW")" "$CLEAN_DIR" "$ALIGN_DIR" \
         "$BASE/logs/preprocess" "$BASE/logs/alignment" "$BASE/logs/download"

# 1. Download and verify MD5 with the validated 16-connection Range method.
#    Single-connection curl repeatedly fails with exit 56 on this ENA file.
$MM run -n ds_code64 python "$SCRIPTS/DS2_fetch_single_parallel.py"
ACTUAL=$(md5sum "$RAW" | awk '{print $1}')
if [ "$ACTUAL" != "$MD5_EXPECT" ]; then
  echo "MD5_FAIL expected=$MD5_EXPECT actual=$ACTUAL"
  exit 1
fi
echo "DOWNLOAD_OK $RUN bytes=$(stat -c %s "$RAW")"

# 2. fastp with the same fixed DS2 parameters used for all other runs.
$MM run -n ds_code64 fastp -i "$RAW" -o "$CLEAN" \
  --qualified_quality_phred 20 --unqualified_percent_limit 30 \
  --length_required 15 --n_base_limit 5 --thread 4 \
  --json "$CLEAN_DIR/$RUN.fastp.json" --html "$CLEAN_DIR/$RUN.fastp.html" \
  > "$BASE/logs/preprocess/fastp_$RUN.log" 2>&1
echo "FASTP_OK $RUN"

# 3. Temporary one-row clean manifest for the validated aligner script.
$MM run -n ds_code64 python - <<PY
import csv
from pathlib import Path
p = Path("$BASE/clean/clean_manifest_add.csv")
row = {
    "Species": "Saccharomyces cerevisiae",
    "Dataset_ID": "$GSE",
    "GSE": "$GSE",
    "Role": "Ribo",
    "Run": "$RUN",
    "Library_Layout": "SINGLE",
    "Condition_Hint": "Ribo_WT+NAA_Replicate_3",
    "Clean_R1": "$CLEAN",
    "Clean_R2": "",
}
with p.open("w", encoding="utf-8", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=list(row))
    w.writeheader()
    w.writerow(row)
PY

# 4. Align with the unchanged, already-validated DS2 alignment script.
$MM run -n ds_code64 python "$SCRIPTS/DS2_align_reads.py" \
  --clean-manifest "$BASE/clean/clean_manifest_add.csv" \
  --qc-report "$BASE/alignment/alignment_qc_add.csv" \
  --index-root "$BASE/index" \
  --align-root "$BASE/alignment" \
  --log-dir "$BASE/logs/alignment"

# 5. Append the new run into checksum / clean / alignment tables.
$MM run -n ds_code64 python "$SCRIPTS/DS2_merge_added_run.py"

# 6. Re-estimate P-site offsets for all usable datasets.
bash "$SCRIPTS/DS2_p_site_offset.sh" 2>&1 | tee "$BASE/logs/DS2_p_site_offset_round2.log"
echo "EXIT=${PIPESTATUS[0]}"
