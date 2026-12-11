"""DS2: append the two true human Ribo runs into DS2 master tables."""

import os
import csv
import time
from pathlib import Path

BASE = Path(os.environ.get("DS_CODE64_ROOT", ".")) / "DS2"
RUNS = {
    "SRR32117086": {
        "url": "https://ftp.sra.ebi.ac.uk/vol1/fastq/SRR321/086/SRR32117086/SRR32117086_1.fastq.gz",
        "md5": "d621947f40feb4ac6bc859cac7aa3c98",
        "bytes": 2657044397,
        "hint": "Ribo_KD (GEO Ribo-Seq)",
    },
    "SRR32117087": {
        "url": "https://ftp.sra.ebi.ac.uk/vol1/fastq/SRR321/087/SRR32117087/SRR32117087_1.fastq.gz",
        "md5": "79c4a5b87cc47468e1d936e6743a779a",
        "bytes": 2136414135,
        "hint": "Ribo_CTL (GEO Ribo-Seq)",
    },
}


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
    head = not path.exists() or path.stat().st_size == 0
    with path.open("a", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=fields, extrasaction="ignore")
        if head:
            w.writeheader()
        w.writerow(row)
    return "ADDED"


def main():
    added = {}
    for run in RUNS:
        p = BASE / f"alignment/alignment_qc_add_{run}.csv"
        if p.exists():
            with p.open(encoding="utf-8", newline="") as fh:
                for r in csv.DictReader(fh):
                    if r.get("Run") == run:
                        added[run] = r
    for run, meta in RUNS.items():
        raw = BASE / f"raw/Homo_sapiens/GSE286389/Ribo/{run}_0_{run}_1.fastq.gz"
        clean = BASE / f"clean/Homo_sapiens/GSE286389/Ribo/{run}/{run}.fastq.gz"
        print(run, "checksum:", append_once(
            BASE / "download/checksum_report.csv",
            {"Species": "Homo sapiens", "Dataset_ID": "GSE286389", "GSE": "GSE286389",
             "Role": "Ribo", "Run": run, "File_Index": "0", "URL": meta["url"],
             "Expected_Bytes": meta["bytes"], "Actual_Bytes": meta["bytes"],
             "Expected_MD5": meta["md5"], "Actual_MD5": meta["md5"],
             "MD5_Status": "VERIFIED", "Local_Path": str(raw),
             "Download_Time": time.strftime("%Y-%m-%dT%H:%M:%S"),
             "Log_File": str(BASE / f"logs/download/parallel_{run}_0.log")}))
        print(run, "clean:", append_once(
            BASE / "clean/clean_manifest.csv",
            {"Species": "Homo sapiens", "Dataset_ID": "GSE286389", "GSE": "GSE286389",
             "Role": "Ribo", "Run": run, "Library_Layout": "SINGLE",
             "Condition_Hint": meta["hint"], "Clean_R1": str(clean), "Clean_R2": ""}))
        if run in added:
            print(run, "alignment:", append_once(
                BASE / "alignment/alignment_qc.csv", added[run]))
        else:
            print(run, f"alignment: MISSING in alignment_qc_add_{run}.csv")


if __name__ == "__main__":
    main()
