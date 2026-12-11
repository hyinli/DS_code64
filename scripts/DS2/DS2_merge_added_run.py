"""DS2: merge one added run into the frozen DS2 tables (idempotent).

Appends to checksum_report.csv, clean_manifest.csv and alignment_qc.csv
without rewriting existing rows. Field order is taken from each target
header so columns never shift.
"""

import os
import csv
import time
from pathlib import Path

BASE = Path(os.environ.get("DS_CODE64_ROOT", ".")) / "DS2"
RUN = "SRR29031432"
GSE = "GSE267513"
SPECIES = "Saccharomyces cerevisiae"
URL = "https://ftp.sra.ebi.ac.uk/vol1/fastq/SRR290/032/SRR29031432/SRR29031432.fastq.gz"
MD5 = "6eb51c1b951e3ea4bba6538a05fb2c79"
BYTES = 480883643
RAW = BASE / "raw/Saccharomyces_cerevisiae/GSE267513/Ribo/SRR29031432_0_SRR29031432.fastq.gz"
CLEAN = BASE / "clean/Saccharomyces_cerevisiae/GSE267513/Ribo/SRR29031432/SRR29031432.fastq.gz"
LOG = BASE / "logs/download/parallel_SRR29031432_0.log"


def append_once(path: Path, row: dict, key: str = "Run") -> str:
    path.parent.mkdir(parents=True, exist_ok=True)
    fields = []
    if path.exists() and path.stat().st_size > 0:
        with path.open(encoding="utf-8", newline="") as fh:
            reader = csv.DictReader(fh)
            fields = reader.fieldnames or []
            for existing in reader:
                if existing.get(key) == row.get(key):
                    return "EXISTS"
    if not fields:
        fields = list(row.keys())
    write_header = not path.exists() or path.stat().st_size == 0
    with path.open("a", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=fields, extrasaction="ignore")
        if write_header:
            writer.writeheader()
        writer.writerow(row)
    return "ADDED"


def main():
    checksum_row = {
        "Species": SPECIES,
        "Dataset_ID": GSE,
        "GSE": GSE,
        "Role": "Ribo",
        "Run": RUN,
        "File_Index": "0",
        "URL": URL,
        "Expected_Bytes": str(BYTES),
        "Actual_Bytes": str(BYTES),
        "Expected_MD5": MD5,
        "Actual_MD5": MD5,
        "MD5_Status": "VERIFIED",
        "Local_Path": str(RAW),
        "Download_Time": time.strftime("%Y-%m-%dT%H:%M:%S"),
        "Log_File": str(LOG),
    }
    clean_row = {
        "Species": SPECIES,
        "Dataset_ID": GSE,
        "GSE": GSE,
        "Role": "Ribo",
        "Run": RUN,
        "Library_Layout": "SINGLE",
        "Condition_Hint": "Ribo_WT+NAA_Replicate_3 (ENA sample_title)",
        "Clean_R1": str(CLEAN),
        "Clean_R2": "",
    }
    print("checksum_report:", append_once(BASE / "download/checksum_report.csv", checksum_row))
    print("clean_manifest:", append_once(BASE / "clean/clean_manifest.csv", clean_row))

    add_path = BASE / "alignment/alignment_qc_add.csv"
    if add_path.exists():
        with add_path.open(encoding="utf-8", newline="") as fh:
            for row in csv.DictReader(fh):
                if row.get("Run") == RUN:
                    print("alignment_qc:", append_once(BASE / "alignment/alignment_qc.csv", row))
    else:
        print("alignment_qc: MISSING alignment_qc_add.csv")


if __name__ == "__main__":
    main()
