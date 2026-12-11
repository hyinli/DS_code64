"""DS_code64 DS2: verify existing genome indices without rebuilding.

Reads index_manifest.csv, checks index file completeness and STAR/bowtie2
success markers, and rewrites the Status column. Used to recover from a
check-condition bug that falsely marked successful STAR indices as FAIL.
"""

import argparse
import csv
import sys
from pathlib import Path

STAR_FILES = ["Genome", "SA", "SAindex", "transcriptInfo.tab", "sjdbList.out.tab"]
BT2_FILES = [
    "genome.1.bt2", "genome.2.bt2", "genome.3.bt2", "genome.4.bt2",
    "genome.rev.1.bt2", "genome.rev.2.bt2",
]


def non_empty(p: Path) -> bool:
    return p.exists() and p.stat().st_size > 0


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--manifest", required=True)
    args = ap.parse_args()
    manifest = Path(args.manifest)

    with manifest.open(encoding="utf-8", newline="") as fh:
        rows = list(csv.DictReader(fh))
    fields = list(rows[0].keys())

    n_fail = 0
    for r in rows:
        idx = Path(r["Index_Dir"])
        log = Path(r["Log_File"])
        aligner = r["Aligner"]
        needed = STAR_FILES if aligner == "STAR" else BT2_FILES
        missing = [f for f in needed if not non_empty(idx / f)]

        log_text = log.read_text(encoding="utf-8", errors="replace") if log.exists() else ""
        if aligner == "STAR":
            success = "finished successfully" in log_text
        else:
            success = "ERROR" not in log_text.upper()

        ok = (not missing) and success and log.exists()
        r["Status"] = "OK" if ok else "FAIL"
        if not ok:
            n_fail += 1
        print(f"{r['Species']} aligner={aligner} status={r['Status']} "
              f"missing={missing} log_success={success}", flush=True)

    with manifest.open("w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=fields)
        w.writeheader()
        w.writerows(rows)

    result = "PASS" if n_fail == 0 else "FAIL"
    print(f"INDEX_VERIFY_RESULT={result} species={len(rows)} failed={n_fail}", flush=True)
    sys.exit(0 if n_fail == 0 else 1)


if __name__ == "__main__":
    main()
