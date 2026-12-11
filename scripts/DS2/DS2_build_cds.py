"""DS_code64 DS2: build uniform longest-CDS FASTA from fixed RefSeq GTF/FASTA.

Rules: longest CDS per gene; exclude <150 codons; exclude internal stop codons;
record start/stop codon and frame checks. No reads are processed here.
"""

import argparse
import csv
import gzip
import re
from collections import defaultdict
from pathlib import Path

from Bio import SeqIO

ATTR = re.compile(r'(\w+)\s+"([^"]+)"')
STOP_CODONS = {"TAA", "TAG", "TGA"}
COMP = str.maketrans("ACGTN", "TGCAN")


def open_text(path):
    return gzip.open(path, "rt") if str(path).endswith(".gz") else open(path, "rt")


def parse_gtf(path):
    tx = defaultdict(lambda: {"seqid": None, "strand": None, "segments": []})
    with open_text(path) as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            p = line.rstrip("\n").split("\t")
            if len(p) < 9 or p[2] != "CDS":
                continue
            attrs = dict(ATTR.findall(p[8]))
            gene = attrs.get("gene_id") or attrs.get("gene")
            tid = attrs.get("transcript_id") or attrs.get("transcript")
            if not gene or not tid:
                continue
            rec = tx[(gene, tid)]
            rec["seqid"] = p[0]
            rec["strand"] = p[6]
            rec["segments"].append((int(p[3]), int(p[4]), int(p[7])))
    return tx


def load_fasta(path):
    with open_text(path) as fh:
        return {rec.id: str(rec.seq).upper() for rec in SeqIO.parse(fh, "fasta")}


def revcomp(seq):
    return seq.translate(COMP)[::-1]


def extract_cds(rec, genome):
    segs = sorted(rec["segments"], reverse=(rec["strand"] == "-"))
    chrom = genome.get(rec["seqid"], "")
    parts = []
    for i, (start, end, frame) in enumerate(segs):
        sub = chrom[start - 1:end]
        if i == 0 and frame in {"0", "1", "2"}:
            sub = sub[int(frame):]
        if rec["strand"] == "-":
            sub = revcomp(sub)
        parts.append(sub)
    return "".join(parts)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--species", required=True)
    ap.add_argument("--gtf", required=True)
    ap.add_argument("--fna", required=True)
    ap.add_argument("--out-fasta", required=True)
    ap.add_argument("--out-mapping", required=True)
    ap.add_argument("--out-qc", required=True)
    args = ap.parse_args()

    tx = parse_gtf(args.gtf)
    genome = load_fasta(args.fna)

    # longest CDS per gene; tie-break by lexicographically smallest transcript ID
    best = {}
    for (gene, tid), rec in tx.items():
        length = sum(e - s + 1 for s, e, _ in rec["segments"])
        if gene not in best or length > best[gene][0] or (
            length == best[gene][0] and tid < best[gene][1]
        ):
            best[gene] = (length, tid, rec)

    stats = defaultdict(int)
    stats["transcripts_with_cds"] = len(tx)
    stats["genes_with_cds"] = len(best)
    rows = []
    fasta_lines = []

    for gene in sorted(best):
        _, tid, rec = best[gene]
        seq = extract_cds(rec, genome)
        seq = seq[:len(seq) // 3 * 3]
        nt = len(seq)
        codons = nt // 3
        if nt == 0:
            stats["excluded_empty"] += 1
            continue
        if codons < 150:
            stats["excluded_short_lt150_codons"] += 1
            continue
        cds_codons = [seq[i:i + 3] for i in range(0, nt, 3)]
        internal_stop = any(c in STOP_CODONS for c in cds_codons[1:-1])
        if internal_stop:
            stats["excluded_internal_stop"] += 1
            continue
        start_ok = cds_codons[0] == "ATG"
        stop_ok = cds_codons[-1] in STOP_CODONS
        stats["start_ATG" if start_ok else "start_non_ATG"] += 1
        stats["stop_canonical" if stop_ok else "stop_non_canonical"] += 1
        stats["retained"] += 1
        header = f"{gene}|{tid}|{codons}"
        fasta_lines.append(">" + header)
        for i in range(0, nt, 60):
            fasta_lines.append(seq[i:i + 60])
        rows.append({
            "Species": args.species, "Gene_ID": gene, "Transcript_ID": tid,
            "SeqID": rec["seqid"], "Strand": rec["strand"],
            "CDS_Length_nt": nt, "CDS_Length_codons": codons,
            "Start_Codon": cds_codons[0], "Stop_Codon": cds_codons[-1],
            "Internal_Stop": "YES" if internal_stop else "NO",
            "Start_ATG": "YES" if start_ok else "NO",
            "Stop_Canonical": "YES" if stop_ok else "NO",
            "Selection_Rule": "longest CDS per gene; tie by transcript_id ascending",
        })

    Path(args.out_fasta).write_text("\n".join(fasta_lines) + "\n", encoding="utf-8")
    with open(args.out_mapping, "w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)

    qc = [
        f"# {args.species} reference CDS QC", "",
        f"- GTF: `{args.gtf}`", f"- FASTA: `{args.fna}`", "",
        "## Counts", "",
    ]
    qc += [f"- {k}: {v}" for k, v in sorted(stats.items())]
    qc += ["", "## Rules", "",
           "1. Longest CDS per gene; ties resolved by transcript ID ascending.",
           "2. Exclude CDS shorter than 150 codons.",
           "3. Exclude CDS with internal stop codon.",
           "4. Trim trailing partial codon; record start/stop codon status.",
           "5. Reverse-strand CDS reverse-complemented and reordered to 5'->3'.", ""]
    Path(args.out_qc).write_text("\n".join(qc), encoding="utf-8")

    print(f"{args.species}: retained={stats['retained']} genes; "
          f"short_excluded={stats['excluded_short_lt150_codons']}; "
          f"internal_stop_excluded={stats['excluded_internal_stop']}")


if __name__ == "__main__":
    main()
