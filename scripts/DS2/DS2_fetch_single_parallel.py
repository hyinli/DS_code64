"""DS2: fetch one FASTQ with 16 HTTP Range connections (resumable).

Reuses the validated transfer() from DS2_download_parallel.py so the added
yeast run uses exactly the same download logic as the original 24 files.
Does not touch checksum_report.csv; the merge script records the run.
"""

import os
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from DS2_download_parallel import transfer  # noqa: E402

BASE = Path(os.environ.get("DS_CODE64_ROOT", ".")) / "DS2"

REC = {
    "Species": "Saccharomyces cerevisiae",
    "Dataset_ID": "GSE267513",
    "GSE": "GSE267513",
    "Role": "Ribo",
    "Run": "SRR29031432",
    "File_Index": "0",
    "URL": "https://ftp.sra.ebi.ac.uk/vol1/fastq/SRR290/032/SRR29031432/SRR29031432.fastq.gz",
    "Bytes": "480883643",
    "MD5_Expected": "6eb51c1b951e3ea4bba6538a05fb2c79",
}


def main():
    status, out, log = transfer(REC, BASE / "raw", BASE / "logs/download", 16)
    size = out.stat().st_size if out.exists() else 0
    print(f"DOWNLOAD_RESULT={status} bytes={size} expected={REC['Bytes']}", flush=True)
    print(f"LOG={log}", flush=True)
    sys.exit(0 if status in {"VERIFIED", "REDOWNLOADED_VERIFIED"} else 1)


if __name__ == "__main__":
    main()
