"""DS2: download true Ribo-seq runs SRR32117086/87 (R1 only).

Replaces the mislabeled mRNA half-life-seq runs SRR32117078/79.
Uses the validated 16-connection Range transfer() from DS2_download_parallel.py.
R1 alone is sufficient: the footprint 5' end is on R1, R2 only re-sequences
the reverse complement of the same short footprint.
"""

import os
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from DS2_download_parallel import transfer  # noqa: E402

BASE = Path(os.environ.get("DS_CODE64_ROOT", ".")) / "DS2"

RECS = [
    {
        "Species": "Homo sapiens",
        "Dataset_ID": "GSE286389",
        "GSE": "GSE286389",
        "Role": "Ribo",
        "Run": "SRR32117086",
        "File_Index": "0",
        "URL": "https://ftp.sra.ebi.ac.uk/vol1/fastq/SRR321/086/SRR32117086/SRR32117086_1.fastq.gz",
        "Bytes": "2657044397",
        "MD5_Expected": "d621947f40feb4ac6bc859cac7aa3c98",
    },
    {
        "Species": "Homo sapiens",
        "Dataset_ID": "GSE286389",
        "GSE": "GSE286389",
        "Role": "Ribo",
        "Run": "SRR32117087",
        "File_Index": "0",
        "URL": "https://ftp.sra.ebi.ac.uk/vol1/fastq/SRR321/087/SRR32117087/SRR32117087_1.fastq.gz",
        "Bytes": "2136414135",
        "MD5_Expected": "79c4a5b87cc47468e1d936e6743a779a",
    },
]


def main():
    for rec in RECS:
        status, out, log = transfer(rec, BASE / "raw", BASE / "logs/download", 16)
        size = out.stat().st_size if out.exists() else 0
        print(f"{rec['Run']} DOWNLOAD_RESULT={status} bytes={size} log={log}", flush=True)
        if status not in {"VERIFIED", "REDOWNLOADED_VERIFIED"}:
            sys.exit(1)


if __name__ == "__main__":
    main()
