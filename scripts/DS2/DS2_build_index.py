"""DS_code64 DS2: build genome indices from frozen references.

human/yeast -> STAR genomeGenerate; E. coli -> bowtie2-build.
Decompresses frozen FASTA/GTF with Python stdlib (no external gzip needed).
Records commands, versions, reference hashes and index manifest.
"""

import argparse
import gzip
import hashlib
import shutil
import subprocess
import sys
import time
from pathlib import Path

SPECIES = {
    "human": {
        "fna": "human_GRCh38p14_genomic.fna.gz",
        "gtf": "human_GRCh38p14_genomic.gtf.gz",
        "aligner": "STAR",
        "extra": ["--genomeSAindexNbases", "14"],
    },
    "yeast": {
        "fna": "yeast_R64_genomic.fna.gz",
        "gtf": "yeast_R64_genomic.gtf.gz",
        "aligner": "STAR",
        # yeast genome ~12 Mb: log2(12e6)/2 - 1 ~= 10.8 -> 10
        "extra": ["--genomeSAindexNbases", "10"],
    },
    "ecoli": {
        "fna": "ecoli_MG1655_genomic.fna.gz",
        "gtf": "ecoli_MG1655_genomic.gtf.gz",
        "aligner": "bowtie2",
        "extra": [],
    },
}
SJDB_OVERHANG = 100
THREADS = 16


def sha256(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(8 * 1024 * 1024), b""):
            h.update(chunk)
    return h.hexdigest()


def gunzip(src: Path, dst: Path) -> None:
    if dst.exists() and dst.stat().st_size > 0:
        return
    with gzip.open(src, "rb") as rf, dst.open("wb") as wf:
        shutil.copyfileobj(rf, wf, 8 * 1024 * 1024)


def tool_version(tool: str) -> str:
    try:
        out = subprocess.run([tool, "--version"], capture_output=True, text=True, timeout=60)
        return (out.stdout or out.stderr).strip().splitlines()[0]
    except Exception:
        return "UNKNOWN"


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--ref-dir", required=True)
    ap.add_argument("--index-root", required=True)
    ap.add_argument("--manifest", required=True)
    ap.add_argument("--log-dir", required=True)
    args = ap.parse_args()

    ref_dir = Path(args.ref_dir)
    index_root = Path(args.index_root)
    manifest = Path(args.manifest)
    log_dir = Path(args.log_dir)
    for p in (index_root, manifest.parent, log_dir):
        p.mkdir(parents=True, exist_ok=True)

    mrows = []
    failed = 0
    t0 = time.time()
    print(f"Index build start {time.strftime('%Y-%m-%dT%H:%M:%S')}", flush=True)

    for sp, cfg in SPECIES.items():
        fna_gz = ref_dir / cfg["fna"]
        gtf_gz = ref_dir / cfg["gtf"]
        idx_dir = index_root / sp
        idx_dir.mkdir(parents=True, exist_ok=True)
        fna = idx_dir / "genome.fa"
        gtf = idx_dir / "genes.gtf"
        log = log_dir / f"index_{sp}.log"
        t1 = time.time()

        print(f"[{sp}] decompressing ...", flush=True)
        gunzip(fna_gz, fna)
        if cfg["aligner"] == "STAR":
            gunzip(gtf_gz, gtf)

        if cfg["aligner"] == "STAR":
            cmd = [
                "STAR", "--runThreadN", str(THREADS), "--runMode", "genomeGenerate",
                "--genomeDir", str(idx_dir), "--genomeFastaFiles", str(fna),
                "--sjdbGTFfile", str(gtf), "--sjdbOverhang", str(SJDB_OVERHANG),
            ] + cfg["extra"]
            # STAR genomeGenerate emits SAindex (no dot), not SA.index/SA.idx.
            prefix_files = ["Genome", "SA", "SAindex", "transcriptInfo.tab", "sjdbList.out.tab"]
        else:
            cmd = ["bowtie2-build", "--threads", str(THREADS), str(fna), str(idx_dir / "genome")]
            prefix_files = ["genome.1.bt2", "genome.4.bt2", "genome.rev.1.bt2"]

        cmdstr = " ".join(cmd)
        print(f"[{sp}] {cmdstr}", flush=True)
        with log.open("w", encoding="utf-8") as lf:
            lf.write(f"{time.strftime('%Y-%m-%dT%H:%M:%S')} {cmdstr}\n")
            proc = subprocess.run(cmd, stdout=lf, stderr=subprocess.STDOUT)

        elapsed = time.time() - t1
        complete = proc.returncode == 0 and all((idx_dir / f).exists() for f in prefix_files)
        if not complete:
            failed += 1
            print(f"[{sp}] FAIL rc={proc.returncode} elapsed={elapsed:.1f}s", flush=True)
        else:
            print(f"[{sp}] OK elapsed={elapsed:.1f}s", flush=True)

        mrows.append({
            "Species": sp, "Aligner": cfg["aligner"],
            "FNA_GZ": str(fna_gz), "FNA_GZ_SHA256": sha256(fna_gz),
            "GTF_GZ": str(gtf_gz), "GTF_GZ_SHA256": sha256(gtf_gz),
            "Index_Dir": str(idx_dir), "SJDB_Overhang": SJDB_OVERHANG if cfg["aligner"] == "STAR" else "",
            "Extra_Params": " ".join(cfg["extra"]),
            "Tool_Version": tool_version(cfg["aligner"]),
            "Status": "OK" if complete else "FAIL",
            "Elapsed_Sec": f"{elapsed:.1f}", "Command": cmdstr, "Log_File": str(log),
        })

    fields = list(mrows[0].keys())
    with manifest.open("w", encoding="utf-8", newline="") as fh:
        import csv
        w = csv.DictWriter(fh, fieldnames=fields)
        w.writeheader()
        w.writerows(mrows)

    print(f"INDEX_RESULT={'PASS' if failed == 0 else 'FAIL'} species={len(SPECIES)} failed={failed} "
          f"total_elapsed={(time.time() - t0) / 60:.1f}min", flush=True)
    sys.exit(0 if failed == 0 else 1)


if __name__ == "__main__":
    main()
