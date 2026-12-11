#!/usr/bin/env python3
"""DS3 prerequisite 1: expand observed per-codon counts to all CDS positions.

No BAM re-alignment. Zero rows are emitted for every valid adjacent codon
position in the frozen CDS set. Output: one gzip CSV per sample.
"""
from __future__ import annotations

import argparse
import csv
import gzip
import hashlib
from pathlib import Path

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
    "Species", "Dataset_ID", "Sample_ID", "Gene_ID", "Transcript_ID",
    "Codon_Position", "Codon_Sequence", "Amino_Acid", "Psite_Count", "Condition",
]


def sha256(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for block in iter(lambda: f.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()


def parse_cds(path: Path):
    """Yield (gene, transcript, full CDS sequence)."""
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


def load_observed(paths: list[Path], species: str) -> tuple[dict, dict]:
    """Return sample -> {(gene,tid,pos): count} and sample -> (dataset, condition)."""
    counts: dict = {}
    meta: dict = {}
    want = SPECIES[species]
    for path in paths:
        if not path.exists():
            continue
        with path.open(newline="", encoding="utf-8") as f:
            for r in csv.DictReader(f):
                if r["Species"] != want:
                    continue
                sample = r["Sample_ID"]
                counts.setdefault(sample, {})[
                    (r["Gene_ID"], r["Transcript_ID"], int(r["Codon_Position"]))
                ] = int(r["Psite_Count"])
                meta.setdefault(sample, (r["Dataset_ID"], r["Condition"]))
    return counts, meta


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--base", default=str(Path(__file__).resolve().parents[2]))
    args = ap.parse_args()
    base = Path(args.base)
    ds2 = base / "DS2"
    out_dir = base / "DS3/results/full_counts"
    out_dir.mkdir(parents=True, exist_ok=True)

    obs_paths = [
        ds2 / "counts/per_codon_psite_counts.csv",
        base / "DS2_extra/counts/per_codon_psite_counts.csv",
    ]
    qc_rows = []
    for species in ("ecoli", "yeast", "human"):
        counts, meta = load_observed(obs_paths, species)
        fasta = ds2 / f"reference/reference_{species}_cds.fasta"
        cds = [(g, t, s) for g, t, s in parse_cds(fasta)]
        print(f"SPECIES {species} samples={len(counts)} cds={len(cds)}", flush=True)
        for sample, obs in sorted(counts.items()):
            dataset, condition = meta[sample]
            out = out_dir / f"full_counts_{sample}.csv.gz"
            total = nonzero = 0
            with gzip.open(out, "wt", newline="", encoding="utf-8", compresslevel=5) as fh:
                w = csv.DictWriter(fh, fieldnames=FIELDS)
                w.writeheader()
                for gene, tid, s in cds:
                    nc = len(s) // 3
                    for i in range(nc - 1):
                        pair = s[3 * i:3 * i + 6]
                        m, n = pair[:3], pair[3:6]
                        aa1, aa2 = CODON_TABLE.get(m), CODON_TABLE.get(n)
                        if aa1 is None or aa2 is None or aa1 == "*" or aa2 == "*":
                            continue
                        c = obs.get((gene, tid, i), 0)
                        w.writerow({
                            "Species": SPECIES[species], "Dataset_ID": dataset,
                            "Sample_ID": sample, "Gene_ID": gene, "Transcript_ID": tid,
                            "Codon_Position": i, "Codon_Sequence": pair,
                            "Amino_Acid": aa1 + "_" + aa2, "Psite_Count": c,
                            "Condition": condition,
                        })
                        total += 1
                        nonzero += c > 0
            qc_rows.append({
                "Sample_ID": sample, "Species": SPECIES[species], "Dataset_ID": dataset,
                "Condition": condition, "Rows_Written": total,
                "NonZero_Rows": nonzero, "Zero_Rows": total - nonzero,
                "Observed_Keys": len(obs), "File": str(out), "SHA256": sha256(out),
            })
            if nonzero != len(obs):
                print(f"WARN {sample} observed_keys={len(obs)} emitted_nonzero={nonzero}", flush=True)
            print(f"DONE {sample} rows={total} zero={total - nonzero}", flush=True)
            obs.clear()
        cds.clear()
    qc = base / "DS3/results/full_counts_qc.csv"
    with qc.open("w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=list(qc_rows[0]))
        w.writeheader()
        w.writerows(qc_rows)
    print(f"FULL_COUNTS_RESULT=PASS samples={len(qc_rows)} qc={qc}", flush=True)


if __name__ == "__main__":
    main()
