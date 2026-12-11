"""DS_code64 DS2: align clean reads to frozen genome indices.

human/yeast -> STAR (genome, unique mapping); E. coli -> bowtie2.
Ribo and RNA aligned independently. Output: MAPQ>=30 filtered, sorted,
indexed BAM plus per-run alignment QC. No P-site counting, no modelling.
Resumable: skips runs whose final BAM and BAI already exist.
"""

import argparse
import csv
import re
import subprocess
import sys
import time
from pathlib import Path

SPECIES_MAP = {
    "Homo sapiens": "human",
    "Saccharomyces cerevisiae": "yeast",
    "Escherichia coli K-12": "ecoli",
}
INTRON_MAX = {"human": 1000000, "yeast": 10000}
MAPQ_MIN = 30
THREADS = 16
# SRR29031391 is SMPAT PacBio long-read subreads (86% >=500nt, max 6885nt),
# not a Ribo-seq footprint library. Excluded from P-site quantification.
EXCLUDED_RUNS = {"SRR29031391"}

# FLAGS to exclude: unmapped(4) + secondary(256) + duplicate(1024) + supplementary(2048)
EXCLUDE_FLAGS = 4 | 256 | 1024 | 2048  # 3332

QFIELDS = [
    "Species", "Dataset_ID", "GSE", "Role", "Run", "Library_Layout", "Aligner",
    "Raw_Clean_Reads", "Uniquely_Mapped", "Final_Reads", "Mapping_Rate_Pct",
    "BAM", "BAI", "Status", "Command", "Log_File",
]


def tool_version(tool: str) -> str:
    try:
        out = subprocess.run([tool, "--version"], capture_output=True, text=True, timeout=60)
        return (out.stdout or out.stderr).strip().splitlines()[0]
    except Exception:
        return "UNKNOWN"


def parse_star_final(path: Path):
    unique = ""
    pct = ""
    if path.exists():
        text = path.read_text(encoding="utf-8", errors="replace")
        m = re.search(r"Uniquely mapped reads number\s*\|\s*(\d+)", text)
        if m:
            unique = int(m.group(1))
        m = re.search(r"Uniquely mapped reads %\s*\|\s*([\d.]+)%", text)
        if m:
            pct = float(m.group(1))
    return unique, pct


def flagstat_mapped(path: Path):
    if not path.exists():
        return ""
    out = subprocess.run(["samtools", "flagstat", str(path)], capture_output=True, text=True)
    for line in out.stdout.splitlines():
        if " mapped (" in line:
            return int(line.split()[0])
    return ""


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--clean-manifest", required=True)
    ap.add_argument("--qc-report", required=True)
    ap.add_argument("--index-root", required=True)
    ap.add_argument("--align-root", required=True)
    ap.add_argument("--log-dir", required=True)
    args = ap.parse_args()

    clean_manifest = Path(args.clean_manifest)
    qc_report = Path(args.qc_report)
    index_root = Path(args.index_root)
    align_root = Path(args.align_root)
    log_dir = Path(args.log_dir)
    for p in (qc_report.parent, align_root, log_dir):
        p.mkdir(parents=True, exist_ok=True)

    with clean_manifest.open(encoding="utf-8", newline="") as fh:
        clean_rows = list(csv.DictReader(fh))

    n_fail = 0
    results = []
    t0 = time.time()
    print(f"Alignment start {time.strftime('%Y-%m-%dT%H:%M:%S')} runs={len(clean_rows)}", flush=True)

    for rec in clean_rows:
        species = rec["Species"]
        sp = SPECIES_MAP.get(species)
        run = rec["Run"]
        role = rec["Role"]
        if run in EXCLUDED_RUNS:
            print(f"{run} EXCLUDED (SMPAT long-read, not Ribo-seq footprint)", flush=True)
            results.append({
                "Species": species, "Dataset_ID": rec["Dataset_ID"], "GSE": rec["GSE"],
                "Role": role, "Run": run, "Library_Layout": rec["Library_Layout"],
                "Aligner": "NA", "Raw_Clean_Reads": "", "Uniquely_Mapped": "",
                "Final_Reads": "", "Mapping_Rate_Pct": "", "BAM": "", "BAI": "",
                "Status": "EXCLUDED", "Command": "", "Log_File": "",
            })
            continue
        paired = rec["Library_Layout"].upper() == "PAIRED"
        r1 = Path(rec["Clean_R1"])
        r2 = Path(rec["Clean_R2"]) if paired and rec["Clean_R2"] else None
        outdir = align_root / sp / rec["Dataset_ID"] / role / run
        outdir.mkdir(parents=True, exist_ok=True)
        log = log_dir / f"align_{run}.log"
        bam = outdir / f"{run}.filtered.bam"
        bai = outdir / f"{run}.filtered.bam.bai"

        if sp is None:
            print(f"FAIL {run} unmapped species={species}", flush=True)
            n_fail += 1
            continue

        aligner = "bowtie2" if sp == "ecoli" else "STAR"
        status = "OK"

        if not (bam.exists() and bam.stat().st_size > 0 and bai.exists()):
            t1 = time.time()
            if aligner == "STAR":
                raw_prefix = outdir / f"{run}."
                align_cmd = [
                    "STAR", "--runThreadN", str(THREADS),
                    "--genomeDir", str(index_root / sp),
                    "--readFilesIn", str(r1), *([str(r2)] if r2 else []),
                    "--readFilesCommand", "zcat",
                    "--outFileNamePrefix", str(raw_prefix),
                    "--outSAMtype", "BAM", "SortedByCoordinate",
                    "--outFilterMultimapNmax", "1",
                    "--outFilterMismatchNmax", "3",
                    "--outFilterMismatchNoverLmax", "0.05",
                    "--outFilterMatchNmin", "16",
                    "--outFilterMatchNminOverLread", "0.66",
                    "--alignIntronMin", "20",
                    "--alignIntronMax", str(INTRON_MAX[sp]),
                    "--alignMatesGapMax", str(INTRON_MAX[sp]),
                ]
                if role == "Ribo":
                    align_cmd += ["--alignEndsType", "EndToEnd"]
                # /mnt/e is NTFS and does not support FIFO files required by STAR.
                # Point STAR tmp to the WSL Linux partition (/tmp on ext4 overlay).
                align_cmd += ["--outTmpDir", f"/tmp/DS2_STAR_{run}"]
                # Cap BAM sort RAM explicitly; SRR29031404 (112M reads) exhausted default.
                align_cmd += ["--limitBAMsortRAM", "30000000000"]
                raw_bam = outdir / f"{run}.Aligned.sortedByCoord.out.bam"
                cmdstr = " ".join(align_cmd)
            else:
                bt = ["bowtie2", "-p", str(THREADS), "-x", str(index_root / sp / "genome")]
                if r2:
                    bt += ["-1", str(r1), "-2", str(r2), "--no-mixed", "--no-discordant"]
                else:
                    bt += ["-U", str(r1)]
                bt += ["--very-sensitive", "-X", "1000"]
                sort_cmd = ["samtools", "sort", "-@", "4", "-o",
                            str(outdir / f"{run}.raw.bam"), "-"]
                raw_bam = outdir / f"{run}.raw.bam"
                cmdstr = " ".join(bt) + " | " + " ".join(sort_cmd)

            # filtering: MAPQ>=30, exclude flags, paired requires properly paired
            filt = ["samtools", "view", "-@", "4", "-b", "-q", str(MAPQ_MIN), "-F", str(EXCLUDE_FLAGS)]
            if r2:
                filt += ["-f", "2"]
            filt += ["-o", str(bam), str(raw_bam)]
            idx_cmd = ["samtools", "index", str(bam)]
            cmdstr += " && " + " ".join(filt) + " && " + " ".join(idx_cmd)

            with log.open("w", encoding="utf-8") as lf:
                lf.write(f"{time.strftime('%Y-%m-%dT%H:%M:%S')} {cmdstr}\n")
                if aligner == "STAR":
                    proc = subprocess.run(align_cmd, stdout=lf, stderr=subprocess.STDOUT)
                    rc = proc.returncode
                else:
                    # bowtie2 stdout (SAM) must stream into samtools sort stdin
                    p_bt = subprocess.Popen(bt, stdout=subprocess.PIPE, stderr=lf)
                    p_sort = subprocess.Popen(sort_cmd, stdin=p_bt.stdout, stdout=lf,
                                              stderr=subprocess.STDOUT)
                    p_bt.stdout.close()
                    p_sort.communicate()
                    p_bt.wait()
                    rc = p_sort.returncode if p_sort.returncode != 0 else p_bt.returncode
                if rc == 0:
                    rc = subprocess.run(filt, stdout=lf, stderr=subprocess.STDOUT).returncode
                if rc == 0:
                    rc = subprocess.run(idx_cmd, stdout=lf, stderr=subprocess.STDOUT).returncode
            if not (bam.exists() and bam.stat().st_size > 0 and bai.exists()):
                status = "FAIL"
                n_fail += 1
            elapsed = time.time() - t1
            print(f"{run} role={role} aligner={aligner} status={status} elapsed={elapsed:.1f}s", flush=True)
        else:
            cmdstr = "RESUMED (existing BAM+BAI)"
            print(f"{run} role={role} aligner={aligner} status=RESUMED", flush=True)

        unique, mpct = parse_star_final(outdir / f"{run}.Log.final.out") if aligner == "STAR" else ("", "")
        final_reads = flagstat_mapped(bam)
        results.append({
            "Species": species, "Dataset_ID": rec["Dataset_ID"], "GSE": rec["GSE"],
            "Role": role, "Run": run, "Library_Layout": rec["Library_Layout"],
            "Aligner": aligner, "Raw_Clean_Reads": "", "Uniquely_Mapped": unique,
            "Final_Reads": final_reads, "Mapping_Rate_Pct": mpct,
            "BAM": str(bam), "BAI": str(bai), "Status": status,
            "Command": cmdstr, "Log_File": str(log),
        })

    with qc_report.open("w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=QFIELDS)
        w.writeheader()
        w.writerows(results)

    result = "PASS" if n_fail == 0 else "FAIL"
    print(f"ALIGN_RESULT={result} runs={len(clean_rows)} failed={n_fail} "
          f"total_elapsed={(time.time() - t0) / 60:.1f}min", flush=True)
    print(f"versions: STAR={tool_version('STAR')} bowtie2={tool_version('bowtie2')} "
          f"samtools={tool_version('samtools')}", flush=True)
    sys.exit(0 if n_fail == 0 else 1)


if __name__ == "__main__":
    main()
