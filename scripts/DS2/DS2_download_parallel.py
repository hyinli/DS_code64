"""DS2: parallel ranged FASTQ download with MD5 verification.

Handles all 24 selected files. Files already present and MD5-correct are
verified in place without re-download. Remaining bytes are fetched as
parallel HTTP Range segments to bypass per-connection throttling.
"""

import argparse
import csv
import hashlib
import shutil
import subprocess
import sys
import time
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path

FIELDS = [
    "Species", "Dataset_ID", "GSE", "Role", "Run", "File_Index",
    "URL", "Expected_Bytes", "Actual_Bytes", "Expected_MD5", "Actual_MD5",
    "MD5_Status", "Local_Path", "Download_Time", "Log_File",
]


def md5_of(path: Path) -> str:
    h = hashlib.md5()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(4 * 1024 * 1024), b""):
            h.update(chunk)
    return h.hexdigest()


def fetch_segment(url: str, start: int, end: int, part: Path, log: Path) -> bool:
    want = end - start + 1
    cmd = [
        "curl", "-fsSL", "--http1.1", "--retry", "5", "--retry-delay", "1",
        "--retry-all-errors", "--connect-timeout", "15", "--max-time", "1800",
        "-r", f"{start}-{end}", "-o", str(part), url,
    ]
    for attempt in range(1, 9):
        if part.exists() and part.stat().st_size == want:
            return True
        if part.exists() and part.stat().st_size > want:
            part.unlink()
        with log.open("a", encoding="utf-8") as lf:
            lf.write(f"{time.strftime('%Y-%m-%dT%H:%M:%S')} seg={start}-{end} attempt={attempt}\n")
        subprocess.run(cmd, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
        if part.exists() and part.stat().st_size == want:
            return True
    return False


def transfer(rec: dict, raw_root: Path, log_dir: Path, workers: int):
    url = rec["URL"]
    expected = int(rec["Bytes"])
    expect_md5 = rec["MD5_Expected"].strip()
    filename = f"{rec['Run']}_{rec['File_Index']}_{url.rsplit('/', 1)[-1]}"
    species = rec["Species"].replace(" ", "_").replace("/", "_")
    out = raw_root / species / rec["Dataset_ID"] / rec["Role"] / filename
    out.parent.mkdir(parents=True, exist_ok=True)
    log = log_dir / f"parallel_{rec['Run']}_{rec['File_Index']}.log"
    partdir = log_dir / f"parts_{rec['Run']}_{rec['File_Index']}"
    partdir.mkdir(parents=True, exist_ok=True)

    if out.exists() and out.stat().st_size == expected and md5_of(out) == expect_md5:
        return "VERIFIED", out, log

    current = out.stat().st_size if out.exists() else 0
    if current > expected:
        out.unlink()
        current = 0

    for full_round in range(2):
        start0 = current if full_round == 0 else 0
        if full_round == 1:
            if out.exists():
                out.unlink()
            for p in partdir.glob("part_*"):
                p.unlink()

        span = expected - start0
        seg_size = max(8 * 1024 * 1024, (span + workers - 1) // workers)
        ranges = []
        cursor = start0
        while cursor < expected:
            end = min(cursor + seg_size - 1, expected - 1)
            ranges.append((cursor, end))
            cursor = end + 1

        with ThreadPoolExecutor(max_workers=workers) as pool:
            futures = {
                pool.submit(fetch_segment, url, a, b, partdir / f"part_{a}_{b}", log): (a, b)
                for a, b in ranges
            }
            ok = True
            for fut in as_completed(futures):
                if not fut.result():
                    ok = False

        if not ok:
            continue

        with out.open("ab") as writer:
            for a, b in ranges:
                part = partdir / f"part_{a}_{b}"
                with part.open("rb") as reader:
                    shutil.copyfileobj(reader, writer, 1024 * 1024)

        if out.stat().st_size == expected and md5_of(out) == expect_md5:
            for p in partdir.glob("part_*"):
                p.unlink()
            return "REDOWNLOADED_VERIFIED", out, log

        current = 0

    return "FAILED", out, log


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--manifest", required=True)
    ap.add_argument("--raw-root", required=True)
    ap.add_argument("--checksum-report", required=True)
    ap.add_argument("--log-dir", required=True)
    ap.add_argument("--workers", type=int, default=16)
    args = ap.parse_args()

    manifest = Path(args.manifest)
    raw_root = Path(args.raw_root)
    report = Path(args.checksum_report)
    log_dir = Path(args.log_dir)
    for p in (raw_root, report.parent, log_dir):
        p.mkdir(parents=True, exist_ok=True)

    with manifest.open(encoding="utf-8", newline="") as fh:
        selected = [r for r in csv.DictReader(fh) if r.get("Selected") == "YES"]

    print(f"Selected files: {len(selected)}  workers={args.workers}", flush=True)
    results = []
    for rec in selected:
        status, out, log = transfer(rec, raw_root, log_dir, args.workers)
        actual_bytes = out.stat().st_size if out.exists() else 0
        actual_md5 = md5_of(out) if out.exists() else ""
        results.append({
            "Species": rec["Species"], "Dataset_ID": rec["Dataset_ID"],
            "GSE": rec["GSE"], "Role": rec["Role"], "Run": rec["Run"],
            "File_Index": rec["File_Index"], "URL": rec["URL"],
            "Expected_Bytes": int(rec["Bytes"]), "Actual_Bytes": actual_bytes,
            "Expected_MD5": rec["MD5_Expected"].strip(), "Actual_MD5": actual_md5,
            "MD5_Status": status, "Local_Path": str(out),
            "Download_Time": time.strftime("%Y-%m-%dT%H:%M:%S"), "Log_File": str(log),
        })
        print(f"{rec['Run']} idx={rec['File_Index']} status={status} bytes={actual_bytes}", flush=True)

    with report.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=FIELDS)
        writer.writeheader()
        writer.writerows(results)

    ok = all(r["MD5_Status"] in {"VERIFIED", "REDOWNLOADED_VERIFIED"} for r in results)
    print(f"CHECKSUM_RESULT={'PASS' if ok else 'FAIL'} rows={len(results)}", flush=True)
    sys.exit(0 if ok else 1)


if __name__ == "__main__":
    main()
