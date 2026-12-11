"""DS_code64 DS2: gene-level RNA-seq expression matrix.

Counts RNA reads whose 5' end maps into a retained gene's CDS, using the
same frozen longest-CDS index as the P-site pipeline. Output is a gene-level
expression matrix to be used ONLY as a covariate in DS3. No differential
expression, no normalization across samples, no modelling.
"""

import argparse
import csv
import sys
from collections import Counter
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from DS2_codon_counts import (  # noqa: E402
    SPECIES_CFG, SPECIES_FULL, build_segments, load_retained, map_pos,
)

RNA_RUNS = [
    ("SRR15446751", "ecoli", "GSE182100"),
    ("SRR15446756", "ecoli", "GSE182100"),
    ("SRR29031404", "yeast", "GSE267513"),
    ("SRR32117084", "human", "GSE286389"),
]
FIELDS = ["Species", "Dataset_ID", "Sample_ID", "Gene_ID", "RNA_Count"]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--alignment-qc", required=True)
    ap.add_argument("--ref-dir", required=True)
    ap.add_argument("--gtf-dir", required=True)
    ap.add_argument("--matrix", required=True)
    ap.add_argument("--qc-report", required=True)
    args = ap.parse_args()

    for p in (Path(args.matrix).parent, Path(args.qc_report).parent):
        p.mkdir(parents=True, exist_ok=True)

    with Path(args.alignment_qc).open(encoding="utf-8", newline="") as fh:
        bam_by_run = {r["Run"]: r["BAM"] for r in csv.DictReader(fh)}

    indices = {}
    for sp, (mapping, gtf, _fasta) in SPECIES_CFG.items():
        retained = load_retained(Path(args.ref_dir) / mapping)
        indices[sp] = build_segments(Path(args.gtf_dir) / gtf, retained)
        print(f"[{sp}] segments={len(indices[sp])}", flush=True)

    qc_rows = []
    with Path(args.matrix).open("w", encoding="utf-8", newline="") as out:
        writer = csv.DictWriter(out, fieldnames=FIELDS)
        writer.writeheader()
        for run, sp, dataset in RNA_RUNS:
            idx = indices[sp]
            starts = {k: [s[0] for s in v] for k, v in idx.items()}
            counts = Counter()
            q = Counter()
            import pysam
            bam = pysam.AlignmentFile(bam_by_run[run], "rb")
            for read in bam.fetch(until_eof=True):
                q["total"] += 1
                if read.is_unmapped or read.is_secondary or read.is_supplementary or read.is_duplicate:
                    continue
                strand = "-" if read.is_reverse else "+"
                key = (read.reference_name, strand)
                segs = idx.get(key)
                if not segs:
                    q["no_segment"] += 1
                    continue
                pos5 = read.reference_end if read.is_reverse else read.reference_start + 1
                mapped = map_pos(pos5, strand, segs, starts[key])
                if not mapped:
                    q["no_segment"] += 1
                    continue
                if len({m[0] for m in mapped}) > 1:
                    q["ambiguous"] += 1
                    continue
                counts[mapped[0][0]] += 1
                q["valid"] += 1
            bam.close()

            for gene, n in sorted(counts.items()):
                writer.writerow({
                    "Species": SPECIES_FULL[sp], "Dataset_ID": dataset,
                    "Sample_ID": run, "Gene_ID": gene, "RNA_Count": n,
                })
            qc_rows.append({
                "Species": SPECIES_FULL[sp], "Dataset_ID": dataset, "Run": run,
                "Total_Reads": q["total"], "Valid_Reads": q["valid"],
                "No_CDS_Segment": q["no_segment"], "Ambiguous_Gene": q["ambiguous"],
                "Genes_Detected": len(counts),
            })
            print(f"{run}: valid={q['valid']} genes={len(counts)} ambiguous={q['ambiguous']}", flush=True)

    with Path(args.qc_report).open("w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(qc_rows[0].keys()))
        w.writeheader(); w.writerows(qc_rows)

    n_fail = sum(1 for q in qc_rows if q["Valid_Reads"] == 0)
    print(f"RNA_MATRIX_RESULT={'PASS' if n_fail == 0 else 'FAIL'} "
          f"samples={len(qc_rows)} failed={n_fail}", flush=True)
    sys.exit(0 if n_fail == 0 else 1)


if __name__ == "__main__":
    main()
