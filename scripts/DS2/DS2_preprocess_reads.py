"""DS_code64 DS2: read preprocessing with fixed fastp parameters.

Scope: adapter/quality/length filtering only. No alignment, no P-site
counting, no effect estimation. Parameters are fixed and recorded.
"""

import argparse
import csv
import json
import subprocess
import sys
import time
from pathlib import Path

# Fixed fastp parameters for DS2 (recorded in report; do not change mid-run).
FASTP_COMMON = [
    "--qualified_quality_phred", "20",
    "--unqualified_percent_limit", "30",
    "--length_required", "15",
    "--n_base_limit", "5",
    "--thread", "4",
]
FASTP_PE_EXTRA = ["--detect_adapter_for_pe"]

QFIELDS = [
    "Species", "Dataset_ID", "GSE", "Role", "Run", "Library_Layout",
    "Input_R1", "Input_R2", "Input_R1_MD5", "Input_R2_MD5",
    "Raw_Reads", "Clean_Reads", "Retention_Pct", "Q30_Before", "Q30_After",
    "Duplication_Rate", "Too_Short_Reads", "Low_Quality_Reads",
    "Clean_R1", "Clean_R2", "Fastp_JSON", "Fastp_HTML",
    "Status", "Command", "Log_File",
]
MFIELDS = [
    "Species", "Dataset_ID", "GSE", "Role", "Run", "Library_Layout",
    "Condition_Hint", "Clean_R1", "Clean_R2",
]


def species_dir(name: str) -> str:
    return name.replace(" ", "_").replace("/", "_")


def blank_qc(species, dataset, gse, role, run, layout, in1, in2, md5_1, md5_2,
             clean_r1, clean_r2, jf, hf, status, cmdstr, log):
    return {
        "Species": species, "Dataset_ID": dataset, "GSE": gse, "Role": role,
        "Run": run, "Library_Layout": layout,
        "Input_R1": str(in1), "Input_R2": str(in2) if in2 else "",
        "Input_R1_MD5": md5_1, "Input_R2_MD5": md5_2,
        "Raw_Reads": "", "Clean_Reads": "", "Retention_Pct": "",
        "Q30_Before": "", "Q30_After": "", "Duplication_Rate": "",
        "Too_Short_Reads": "", "Low_Quality_Reads": "",
        "Clean_R1": str(clean_r1), "Clean_R2": str(clean_r2) if clean_r2 else "",
        "Fastp_JSON": str(jf), "Fastp_HTML": str(hf),
        "Status": status, "Command": cmdstr, "Log_File": str(log),
    }


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--manifest", required=True)
    ap.add_argument("--checksum-report", required=True)
    ap.add_argument("--raw-root", required=True)
    ap.add_argument("--clean-root", required=True)
    ap.add_argument("--qc-report", required=True)
    ap.add_argument("--clean-manifest", required=True)
    ap.add_argument("--log-dir", required=True)
    args = ap.parse_args()

    raw_root = Path(args.raw_root)
    clean_root = Path(args.clean_root)
    qc_report = Path(args.qc_report)
    clean_manifest = Path(args.clean_manifest)
    log_dir = Path(args.log_dir)
    for p in (clean_root, qc_report.parent, clean_manifest.parent, log_dir):
        p.mkdir(parents=True, exist_ok=True)

    md5map = {}
    with Path(args.checksum_report).open(encoding="utf-8", newline="") as fh:
        for r in csv.DictReader(fh):
            md5map[Path(r["Local_Path"]).name] = r["Actual_MD5"]

    with Path(args.manifest).open(encoding="utf-8", newline="") as fh:
        selected = [r for r in csv.DictReader(fh) if r.get("Selected") == "YES"]

    groups = {}
    for r in selected:
        key = (r["Species"], r["Dataset_ID"], r["GSE"], r["Role"], r["Run"])
        g = groups.setdefault(key, {
            "layout": r["Library_Layout"],
            "cond": r["Condition_Hint"],
            "files": {},
        })
        idx = int(r["File_Index"])
        url = r["URL"]
        fname = f"{r['Run']}_{idx}_{url.rsplit('/', 1)[-1]}"
        g["files"][idx] = raw_root / species_dir(r["Species"]) / r["Dataset_ID"] / r["Role"] / fname

    print(f"Selected runs: {len(groups)}  files: {len(selected)}", flush=True)
    n_fail = 0
    qcrows, mfrows = [], []

    for key in sorted(groups):
        species, dataset, gse, role, run = key
        g = groups[key]
        paired = g["layout"].upper() == "PAIRED"
        expected_idx = [0, 1] if paired else [0]
        missing = [i for i in expected_idx if i not in g["files"]]

        outdir = clean_root / species_dir(species) / dataset / role / run
        outdir.mkdir(parents=True, exist_ok=True)
        log = log_dir / f"fastp_{run}.log"
        jf = outdir / f"{run}.fastp.json"
        hf = outdir / f"{run}.fastp.html"
        clean_r1 = outdir / (f"{run}_R1.fastq.gz" if paired else f"{run}.fastq.gz")
        clean_r2 = outdir / f"{run}_R2.fastq.gz" if paired else None

        in1 = g["files"].get(0)
        in2 = g["files"].get(1) if paired else None
        md5_1 = md5map.get(in1.name, "") if in1 else ""
        md5_2 = md5map.get(in2.name, "") if in2 else ""

        if missing:
            print(f"FAIL {run} missing_idx={missing}", flush=True)
            n_fail += 1
            qcrows.append(blank_qc(species, dataset, gse, role, run, g["layout"],
                                   in1, in2, md5_1, md5_2, clean_r1, clean_r2,
                                   jf, hf, "MISSING_INPUT", "", log))
            continue

        cmd = ["fastp", "-i", str(in1)]
        if paired:
            cmd += ["-I", str(in2)]
        cmd += ["-o", str(clean_r1)]
        if paired:
            cmd += ["-O", str(clean_r2)]
        cmd += FASTP_COMMON
        if paired:
            cmd += FASTP_PE_EXTRA
        cmd += ["--json", str(jf), "--html", str(hf)]
        cmdstr = " ".join(cmd)

        with log.open("w", encoding="utf-8") as lf:
            lf.write(f"{time.strftime('%Y-%m-%dT%H:%M:%S')} {cmdstr}\n")
            proc = subprocess.run(cmd, stdout=lf, stderr=subprocess.STDOUT)

        if proc.returncode != 0 or not jf.exists():
            print(f"FAIL {run} fastp_exit={proc.returncode}", flush=True)
            n_fail += 1
            qcrows.append(blank_qc(species, dataset, gse, role, run, g["layout"],
                                   in1, in2, md5_1, md5_2, clean_r1, clean_r2,
                                   jf, hf, "FASTP_FAILED", cmdstr, log))
            continue

        data = json.loads(jf.read_text(encoding="utf-8"))
        summary = data["summary"]
        # fastp 1.4.x uses before_filtering/after_filtering; older used before/after.
        before = summary.get("before_filtering") or summary.get("before") or {}
        after = summary.get("after_filtering") or summary.get("after") or {}
        filt = data.get("filtering_result", {})
        dup = data.get("deduplication", {})
        raw_n = before["total_reads"]
        clean_n = after["total_reads"]
        retention = (100.0 * clean_n / raw_n) if raw_n else 0.0

        row = blank_qc(species, dataset, gse, role, run, g["layout"],
                       in1, in2, md5_1, md5_2, clean_r1, clean_r2,
                       jf, hf, "OK", cmdstr, log)
        row.update({
            "Raw_Reads": raw_n, "Clean_Reads": clean_n,
            "Retention_Pct": f"{retention:.2f}",
            "Q30_Before": f"{before.get('q30_rate', 0):.4f}",
            "Q30_After": f"{after.get('q30_rate', 0):.4f}",
            "Duplication_Rate": f"{dup.get('rate', 0):.4f}",
            "Too_Short_Reads": filt.get("too_short_reads", ""),
            "Low_Quality_Reads": filt.get("low_quality_reads", ""),
        })
        qcrows.append(row)
        mfrows.append({
            "Species": species, "Dataset_ID": dataset, "GSE": gse,
            "Role": role, "Run": run, "Library_Layout": g["layout"],
            "Condition_Hint": g["cond"],
            "Clean_R1": str(clean_r1), "Clean_R2": str(clean_r2) if clean_r2 else "",
        })
        print(f"{run} layout={g['layout']} raw={raw_n} clean={clean_n} retention={retention:.2f}%", flush=True)

    with qc_report.open("w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=QFIELDS)
        w.writeheader()
        w.writerows(qcrows)
    with clean_manifest.open("w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=MFIELDS)
        w.writeheader()
        w.writerows(mfrows)

    result = "PASS" if n_fail == 0 else "FAIL"
    print(f"PREPROCESS_RESULT={result} runs={len(groups)} files={len(selected)} failed={n_fail}", flush=True)
    sys.exit(0 if n_fail == 0 else 1)


if __name__ == "__main__":
    main()
