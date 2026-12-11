"""DS_code64 DS2: download selected FASTQ files with resume and MD5 verification."""

import argparse
import csv
import hashlib
import shutil
import subprocess
import sys
import time
from pathlib import Path


def md5_of(path: Path) -> str:
    h = hashlib.md5()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(1024 * 1024), b""):
            h.update(chunk)
    return h.hexdigest()


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--manifest", required=True)
    ap.add_argument("--raw-root", required=True)
    ap.add_argument("--checksum-report", required=True)
    ap.add_argument("--log-dir", required=True)
    args = ap.parse_args()

    manifest = Path(args.manifest)
    raw_root = Path(args.raw_root)
    report = Path(args.checksum_report)
    log_dir = Path(args.log_dir)
    log_dir.mkdir(parents=True, exist_ok=True)
    report.parent.mkdir(parents=True, exist_ok=True)
    raw_root.mkdir(parents=True, exist_ok=True)

    with manifest.open(encoding="utf-8", newline="") as fh:
        selected = [r for r in csv.DictReader(fh) if r.get("Selected") == "YES"]

    total_bytes = sum(int(r["Bytes"]) for r in selected if r["Bytes"].isdigit())
    free = shutil.disk_usage(raw_root).free
    print(f"Selected files: {len(selected)}  total_bytes={total_bytes}  free_bytes={free}", flush=True)
    if free < total_bytes * 1.2:
        print("ERROR: insufficient disk space (need >=1.2x total)", flush=True)
        sys.exit(1)

    fields = ["Species", "Dataset_ID", "GSE", "Role", "Run", "File_Index",
              "URL", "Expected_Bytes", "Actual_Bytes", "Expected_MD5", "Actual_MD5",
              "MD5_Status", "Local_Path", "Download_Time", "Log_File"]
    results = []

    for r in selected:
        run = r["Run"]
        idx = r["File_Index"]
        url = r["URL"]
        expected_md5 = r["MD5_Expected"].strip()
        expected_size = int(r["Bytes"]) if r["Bytes"].isdigit() else -1
        filename = f"{run}_{idx}_{url.rsplit('/', 1)[-1]}"
        species_dir = r["Species"].replace(" ", "_").replace("/", "_")
        out = raw_root / species_dir / r["Dataset_ID"] / r["Role"] / filename
        out.parent.mkdir(parents=True, exist_ok=True)
        log = log_dir / f"download_{run}_{idx}.log"

        status = "PENDING"
        verified = False
        with log.open("a", encoding="utf-8") as lf:
            lf.write(f"=== {time.strftime('%Y-%m-%dT%H:%M:%S')} {run} {url} ===\n")
            for attempt in range(1, 9):
                if out.exists() and expected_size > 0 and out.stat().st_size == expected_size:
                    actual = md5_of(out)
                    if actual == expected_md5:
                        status = "VERIFIED" if attempt == 1 else "REDOWNLOADED_VERIFIED"
                        verified = True
                        break
                    lf.write(f"MD5 mismatch on complete file: expected={expected_md5} actual={actual}\n")
                    out.unlink()
                cmd = ["curl", "-fL", "--http1.1", "--retry", "3", "--retry-delay", "1",
                       "--retry-all-errors", "--connect-timeout", "15",
                       "--max-time", "7200", "-C", "-", "-o", str(out), url]
                if out.exists() and expected_size > 0 and out.stat().st_size > expected_size:
                    out.unlink()
                proc = subprocess.run(cmd, stdout=lf, stderr=subprocess.STDOUT)
                current = out.stat().st_size if out.exists() else 0
                lf.write(f"attempt={attempt} curl_exit={proc.returncode} partial_bytes={current}\n")
                if proc.returncode != 0:
                    status = f"CURL_FAILED_{proc.returncode}"
                    continue
                actual = md5_of(out)
                if actual == expected_md5:
                    status = "VERIFIED" if attempt == 1 else "REDOWNLOADED_VERIFIED"
                    verified = True
                    break
                status = "MD5_MISMATCH"
                lf.write(f"MD5 mismatch: expected={expected_md5} actual={actual}\n")
                if out.exists():
                    out.unlink()
            if not verified:
                lf.write(f"FINAL_STATUS={status}\n")

        results.append({
            "Species": r["Species"], "Dataset_ID": r["Dataset_ID"], "GSE": r["GSE"],
            "Role": r["Role"], "Run": run, "File_Index": idx, "URL": url,
            "Expected_Bytes": expected_size, "Actual_Bytes": out.stat().st_size if out.exists() else 0,
            "Expected_MD5": expected_md5, "Actual_MD5": md5_of(out) if out.exists() else "",
            "MD5_Status": status, "Local_Path": str(out),
            "Download_Time": time.strftime("%Y-%m-%dT%H:%M:%S"), "Log_File": str(log),
        })
        print(f"{run} idx={idx} status={status} bytes={results[-1]['Actual_Bytes']}", flush=True)
        if status not in {"VERIFIED", "REDOWNLOADED_VERIFIED"}:
            print(f"WARN: {run} idx={idx} not verified; continuing with remaining files; final result will be FAIL", flush=True)

    with report.open("w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=fields)
        w.writeheader()
        w.writerows(results)

    ok = all(r["MD5_Status"] in {"VERIFIED", "REDOWNLOADED_VERIFIED"} for r in results)
    print(f"CHECKSUM_RESULT={'PASS' if ok else 'FAIL'} rows={len(results)}", flush=True)
    sys.exit(0 if ok else 1)


if __name__ == "__main__":
    main()
