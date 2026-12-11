#!/usr/bin/env python3
"""DS3 prerequisite 2: RNAplfold-derived per-codon single-strand probability.

Preregistered parameters: RNAplfold -W 150 -L 100 at 37 C.
Output: per adjacent-pair position, mean P_unpaired over the first codon (M)
and the second codon (N). Cached by (species, transcript, CDS SHA-256, W, L, T).
"""
from __future__ import annotations

import argparse
import csv
import gzip
import hashlib
import subprocess
import tempfile
from pathlib import Path

from multiprocessing import Pool

W, L, TEMP = 150, 100, 37
BASES = "TCAG"
AAS = "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"
CODON_TABLE = {
    a + b + c: aa
    for (a, b, c), aa in zip(
        ((x, y, z) for x in BASES for y in BASES for z in BASES), AAS
    )
}
SPECIES = {
    "ecoli": "Escherichia coli K-12",
    "yeast": "Saccharomyces cerevisiae",
    "human": "Homo sapiens",
}
FIELDS = [
    "Species", "Gene_ID", "Transcript_ID", "Codon_Position",
    "P_unpaired_M", "P_unpaired_N",
]


def parse_cds(path: Path):
    gene = tid = None
    seq = []
    with path.open() as f:
        for line in f:
            if line.startswith(">"):
                if gene is not None:
                    yield gene, tid, "".join(seq)
                parts = line[1:].strip().split("|")
                gene, tid = parts[0], parts[1]
                seq = []
            else:
                seq.append(line.strip())
    if gene is not None:
        yield gene, tid, "".join(seq)


def plfold_per_base(seq: str, tmp_root: str) -> list[float]:
    """Run RNAplfold once; return per-nucleotide probability of being unpaired."""
    # -u controls only the output columns (unpaired-stretch lengths printed).
    # -u 1 yields per-nucleotide unpaired probability; folding uses W/L/T above.
    cmd = ["RNAplfold", "-W", str(W), "-L", str(L), "-T", str(TEMP), "-u", "1"]
    fasta = f">seq\n{seq}\n"
    with tempfile.TemporaryDirectory(dir=tmp_root) as td:
        p = subprocess.run(cmd, input=fasta, text=True, capture_output=True, cwd=td)
        if p.returncode != 0:
            raise RuntimeError(f"RNAplfold failed rc={p.returncode}: {p.stderr[-500:]}")
        files = sorted(Path(td).iterdir())
        # RNAplfold 2.8 writes unpaired probabilities to <prefix>_lunp, never stdout.
        up_files = [f for f in files if f.name.endswith("_lunp")]
        if not up_files:
            raise RuntimeError(
                f"RNAplfold missing _lunp; files={[f.name for f in files]}; "
                f"stderr={p.stderr[-300:]!r}"
            )
        text = up_files[0].read_text(encoding="utf-8", errors="ignore")

    vals = []
    for line in text.splitlines():
        if not line.strip() or line.lstrip().startswith("#"):
            continue
        parts = line.split()
        if len(parts) < 2:
            continue
        try:
            pos = int(parts[0])
            pu = float(parts[1]) if parts[1] != "NA" else 0.0
        except (ValueError, IndexError):
            continue
        if pos == len(vals) + 1:
            vals.append(pu)
    if len(vals) != len(seq):
        raise RuntimeError(
            f"RNAplfold length mismatch: {len(vals)} vs {len(seq)}; "
            f"up_head={text[:200]!r}"
        )
    return vals


def worker(task: tuple) -> tuple:
    species, gene, tid, seq, cache_dir = task
    key = hashlib.sha256(
        f"{species}|{tid}|{W}|{L}|{TEMP}|{seq}".encode()
    ).hexdigest()[:32]
    cache = Path(cache_dir) / f"{key}.csv"
    if cache.exists():
        try:
            with cache.open(newline="", encoding="utf-8") as f:
                rows = list(csv.reader(f))
            return "CACHE", gene, tid, len(rows), rows
        except Exception:
            pass
    try:
        pu = plfold_per_base(seq, cache_dir)
    except Exception as exc:
        return "FAIL", gene, tid, str(exc), None
    rows = []
    nc = len(seq) // 3
    for i in range(nc - 1):
        m, n = seq[3 * i:3 * i + 3], seq[3 * i + 3:3 * i + 6]
        if (CODON_TABLE.get(m) in (None, "*")) or (CODON_TABLE.get(n) in (None, "*")):
            continue
        pm = sum(pu[3 * i:3 * i + 3]) / 3.0
        pn = sum(pu[3 * i + 3:3 * i + 6]) / 3.0
        rows.append([str(i), f"{pm:.6f}", f"{pn:.6f}"])
    with cache.open("w", newline="", encoding="utf-8") as f:
        csv.writer(f).writerows(rows)
    return "OK", gene, tid, len(rows), rows


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--base", default=str(Path(__file__).resolve().parents[2]))
    ap.add_argument("--species", choices=("ecoli", "yeast", "human"), required=True)
    ap.add_argument("--limit", type=int, default=0, help="CDS cap for benchmark")
    ap.add_argument("--workers", type=int, default=8)
    args = ap.parse_args()
    base = Path(args.base)
    cache_dir = base / "DS3/results/structure/cache" / args.species
    cache_dir.mkdir(parents=True, exist_ok=True)
    out_dir = base / "DS3/results/structure"
    out_dir.mkdir(parents=True, exist_ok=True)

    fasta = base / f"DS2/reference/reference_{args.species}_cds.fasta"
    tasks = []
    for i, (gene, tid, seq) in enumerate(parse_cds(fasta)):
        if args.limit and i >= args.limit:
            break
        tasks.append((args.species, gene, tid, seq, str(cache_dir)))
    print(f"SPECIES {args.species} cds={len(tasks)} workers={args.workers}", flush=True)

    out = out_dir / f"structure_{args.species}.csv.gz"
    ok = cached = failed = written = 0
    failures = []
    with gzip.open(out, "wt", newline="", encoding="utf-8", compresslevel=5) as fh:
        w = csv.writer(fh)
        w.writerow(FIELDS)
        with Pool(args.workers) as pool:
            for status, gene, tid, info, rows in pool.imap_unordered(worker, tasks, chunksize=1):
                if status == "FAIL":
                    failed += 1
                    failures.append(f"{gene}|{tid}:{info}")
                    continue
                if status == "CACHE":
                    cached += 1
                else:
                    ok += 1
                for row in rows:
                    w.writerow([SPECIES[args.species], gene, tid] + row)
                    written += 1
    fail_log = out_dir / f"structure_{args.species}_failures.txt"
    fail_log.write_text("\n".join(failures), encoding="utf-8")
    print(f"STRUCTURE_RESULT species={args.species} rows={written} "
          f"computed={ok} cached={cached} failed={failed} out={out}", flush=True)
    if failed:
        print(f"FAILURES_SAMPLE={failures[:5]}", flush=True)
        raise SystemExit(2)


if __name__ == "__main__":
    main()
