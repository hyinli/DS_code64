"""DS2: replace existing human Ribo alignment rows with retrimmed QC."""

import os
import csv
from pathlib import Path

BASE = Path(os.environ.get("DS_CODE64_ROOT", ".")) / "DS2"
RUNS = {"SRR32117086", "SRR32117087"}


def main():
    fresh = {}
    for run in RUNS:
        p = BASE / f"alignment/alignment_qc_add_{run}.csv"
        with p.open(encoding="utf-8", newline="") as fh:
            for r in csv.DictReader(fh):
                if r.get("Run") == run:
                    fresh[run] = r
    if len(fresh) != 2:
        raise SystemExit(f"ERROR: expected 2 fresh rows, got {len(fresh)}")

    qc = BASE / "alignment/alignment_qc.csv"
    with qc.open(encoding="utf-8", newline="") as fh:
        reader = csv.DictReader(fh)
        fields = reader.fieldnames or []
        rows = list(reader)
    out, seen = [], set()
    for r in rows:
        if r.get("Run") in fresh:
            out.append(fresh[r["Run"]])
            seen.add(r["Run"])
        else:
            out.append(r)
    for run, row in fresh.items():
        if run not in seen:
            out.append(row)
    with qc.open("w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=fields)
        w.writeheader()
        w.writerows(out)
    for run in sorted(fresh):
        print(f"{run}: map%={fresh[run].get('Mapping_Rate_Pct')} "
              f"final={fresh[run].get('Final_Reads')} status={fresh[run].get('Status')}")


if __name__ == "__main__":
    main()
