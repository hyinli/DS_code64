"""DS2: record the human Ribo sample swap without deleting any history.

Marks SRR32117078/79 as INVALID_LIBRARY (mRNA half-life-seq, not Ribo-seq)
in alignment_qc.csv / clean_manifest.csv, so downstream P-site code excludes
them by Status. Appends the true Ribo runs from the add-table if present.
"""

import os
import csv
import shutil
from pathlib import Path

BASE = Path(os.environ.get("DS_CODE64_ROOT", ".")) / "DS2"
INVALID = {"SRR32117078", "SRR32117079"}
REASON = "INVALID_LIBRARY: GEO states mRNA half-life-seq (t1/2), not Ribo-seq; 150nt reads"


def rewrite(path: Path, status_field: str):
    if not path.exists():
        print(f"{path.name}: MISSING")
        return
    backup = path.with_suffix(path.suffix + ".pre_swap")
    if not backup.exists():
        shutil.copy2(path, backup)
    with path.open(encoding="utf-8", newline="") as fh:
        reader = csv.DictReader(fh)
        fields = reader.fieldnames or []
        rows = list(reader)
    n = 0
    for r in rows:
        if r.get("Run") in INVALID:
            if status_field in r:
                r[status_field] = "EXCLUDED"
            if "Command" in r:
                r["Command"] = REASON
            if "Condition_Hint" in r:
                r["Condition_Hint"] = REASON
            n += 1
    with path.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=fields)
        writer.writeheader()
        writer.writerows(rows)
    print(f"{path.name}: marked {n} rows EXCLUDED backup={backup.name}")


def main():
    rewrite(BASE / "alignment/alignment_qc.csv", "Status")
    rewrite(BASE / "clean/clean_manifest.csv", "Status")


if __name__ == "__main__":
    main()
