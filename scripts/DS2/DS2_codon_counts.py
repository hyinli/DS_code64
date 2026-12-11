"""DS_code64 DS2: per-codon P-site count matrix.

For each usable Ribo run, compute the P-site from each read's 5' end using
the read-length-specific offset estimated in DS2_p_site_offset.py, map it to
a gene's CDS codon index, and emit one row per occupied codon position with
the adjacent codon pair (6 nt) as the model's Codon_Sequence.

Scope: counts only. NO normalization, NO interaction model, NO negative
controls, NO effect sizes. Output schema matches DS3 REQUIRED_COLUMNS.
"""

import argparse
import csv
import gzip
import re
import sys
from bisect import bisect_right
from collections import Counter, defaultdict
from pathlib import Path

BASES = "TCAG"
AAS = "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"
CODON_TABLE = {
    a + b + c: aa
    for (a, b, c), aa in zip(
        ((x, y, z) for x in BASES for y in BASES for z in BASES), AAS
    )
}
ATTR = re.compile(r'(\w+)\s+"([^"]+)"')
UPSTREAM = 200
MIN_LEN_READS = 200

# Simplified condition labels, derived from clean_manifest Condition_Hint /
# GEO sample titles. Kept explicit and auditable for DS3 condition permutation.
CONDITION_MAP = {
    "SRR15446784": "N_lim",
    "SRR15446789": "P_lim",
    "SRR29031422": "dcp2_pab1_AID_NAA",
    "SRR29031432": "WT_NAA",
    "SRR32117086": "KD",
    "SRR32117087": "CTL",
    "SRR29550569": "WT_1",
    "SRR29550568": "WT_2",
    "SRR30561646": "no_stress",
    "SRR30561645": "low_mg",
}
SPECIES_FULL = {
    "ecoli": "Escherichia coli K-12",
    "yeast": "Saccharomyces cerevisiae",
    "human": "Homo sapiens",
}
SPECIES_CFG = {
    "human": ("reference_human_gene_transcript_mapping.csv", "human_GRCh38p14_genomic.gtf.gz", "reference_human_cds.fasta"),
    "yeast": ("reference_yeast_gene_transcript_mapping.csv", "yeast_R64_genomic.gtf.gz", "reference_yeast_cds.fasta"),
    "ecoli": ("reference_ecoli_gene_transcript_mapping.csv", "ecoli_MG1655_genomic.gtf.gz", "reference_ecoli_cds.fasta"),
}
COUNT_FIELDS = [
    "Species", "Dataset_ID", "Sample_ID", "Gene_ID", "Transcript_ID",
    "Codon_Position", "Codon_Sequence", "Amino_Acid",
    "Psite_Count", "Condition",
]


def open_text(path):
    return gzip.open(path, "rt") if str(path).endswith(".gz") else open(path, "rt")


def load_retained(mapping_csv):
    retained = set()
    with open(mapping_csv, encoding="utf-8", newline="") as fh:
        for r in csv.DictReader(fh):
            if r["Internal_Stop"] == "NO":
                retained.add((r["Gene_ID"], r["Transcript_ID"]))
    return retained


def build_segments(gtf, retained):
    """index[(chrom,strand)] = list of (gs,ge,cum,gene,tid,cds_len)."""
    tx = defaultdict(lambda: {"seqid": None, "strand": None, "segments": []})
    with open_text(gtf) as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            p = line.rstrip("\n").split("\t")
            if len(p) < 9 or p[2] != "CDS":
                continue
            attrs = dict(ATTR.findall(p[8]))
            gene = attrs.get("gene_id") or attrs.get("gene")
            tid = attrs.get("transcript_id") or attrs.get("transcript")
            if (gene, tid) not in retained:
                continue
            rec = tx[(gene, tid)]
            rec["seqid"] = p[0]
            rec["strand"] = p[6]
            rec["segments"].append((int(p[3]), int(p[4]), int(p[7])))

    index = defaultdict(list)
    for (gene, tid), rec in tx.items():
        segs = sorted(rec["segments"], reverse=(rec["strand"] == "-"))
        strand = rec["strand"]
        cum = 0
        built = []
        for i, (s, e, frame) in enumerate(segs):
            gs, ge = s, e
            if i == 0 and frame in {"0", "1", "2"}:
                if strand == "+":
                    gs = s + int(frame)
                else:
                    ge = e - int(frame)
            if ge < gs:
                continue
            built.append((gs, ge, cum))
            cum += ge - gs + 1
        if cum == 0:
            continue
        for gs, ge, off in built:
            index[(rec["seqid"], strand)].append((gs, ge, off, gene, tid, cum))
    for key in index:
        index[key].sort()
    return index


def load_cds_fasta(path):
    seqs, name, buf = {}, None, []
    with open(path, encoding="utf-8") as fh:
        for line in fh:
            line = line.rstrip()
            if line.startswith(">"):
                if name is not None:
                    seqs[name] = "".join(buf)
                parts = line[1:].split("|")
                name = (parts[0], parts[1])
                buf = []
            elif line:
                buf.append(line.upper())
        if name is not None:
            seqs[name] = "".join(buf)
    return seqs


def map_pos(pos5, strand, segs, starts):
    """Return all (gene,tid,cds_pos,cds_len) candidates for a 5' position."""
    res = []
    i = bisect_right(starts, pos5) - 1
    if i < 0:
        return res
    gs, ge, cum, gene, tid, cds_len = segs[i]
    if pos5 <= ge:
        cds_pos = cum + (pos5 - gs) if strand == "+" else cum + (ge - pos5)
        res.append((gene, tid, cds_pos, cds_len))
    elif i + 1 < len(segs):
        ngs, nge, ncum, ngene, ntid, nlen = segs[i + 1]
        if ncum == 0 and ngs > pos5:
            gap = ngs - pos5
            if gap <= UPSTREAM:
                res.append((ngene, ntid, -gap, nlen))
    return res


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--dataset-table", required=True)
    ap.add_argument("--offset-table", required=True)
    ap.add_argument("--alignment-qc", required=True)
    ap.add_argument("--ref-dir", required=True)
    ap.add_argument("--gtf-dir", required=True)
    ap.add_argument("--count-table", required=True)
    ap.add_argument("--qc-report", required=True)
    ap.add_argument("--sparsity-report", required=True)
    args = ap.parse_args()

    for p in (Path(args.count_table).parent, Path(args.qc_report).parent,
              Path(args.sparsity_report).parent):
        p.mkdir(parents=True, exist_ok=True)

    with Path(args.dataset_table).open(encoding="utf-8", newline="") as fh:
        runs = [r for r in csv.DictReader(fh) if r["Status"] == "OK"]
    offset_by_run = defaultdict(dict)
    with Path(args.offset_table).open(encoding="utf-8", newline="") as fh:
        for r in csv.DictReader(fh):
            if int(r["N_Reads"]) >= MIN_LEN_READS:
                offset_by_run[r["Run"]][int(r["Read_Length"])] = int(r["Offset"])
    with Path(args.alignment_qc).open(encoding="utf-8", newline="") as fh:
        bam_by_run = {r["Run"]: r["BAM"] for r in csv.DictReader(fh)}

    indices, cdss = {}, {}
    for sp, (mapping, gtf, fasta) in SPECIES_CFG.items():
        retained = load_retained(Path(args.ref_dir) / mapping)
        indices[sp] = build_segments(Path(args.gtf_dir) / gtf, retained)
        cdss[sp] = load_cds_fasta(Path(args.ref_dir) / fasta)
        print(f"[{sp}] segments={len(indices[sp])} cds={len(cdss[sp])}", flush=True)

    qc_rows = []
    sparsity_count = Counter()
    sparsity_genes = defaultdict(set)
    with Path(args.count_table).open("w", encoding="utf-8", newline="") as out:
        writer = csv.DictWriter(out, fieldnames=COUNT_FIELDS)
        writer.writeheader()
        for r in runs:
            run = r["Run"]
            sp = ("ecoli" if r["Species"].startswith("Escherichia") else
                  "yeast" if r["Species"].startswith("Saccharomyces") else "human")
            idx = indices[sp]
            starts = {k: [s[0] for s in v] for k, v in idx.items()}
            offs = offset_by_run.get(run, {})
            counts = Counter()
            q = Counter()
            import pysam
            bam = pysam.AlignmentFile(bam_by_run[run], "rb")
            for read in bam.fetch(until_eof=True):
                q["total"] += 1
                if read.is_unmapped or read.is_secondary or read.is_supplementary or read.is_duplicate:
                    continue
                L = read.query_length
                if L not in offs:
                    q["no_offset"] += 1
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
                gene, tid, cds_pos, cds_len = mapped[0]
                psite = cds_pos + offs[L]
                codon_idx = psite // 3 if psite >= 0 else -1
                ncodon = cds_len // 3
                if codon_idx < 0 or codon_idx >= ncodon - 1:
                    q["out_of_range"] += 1
                    continue
                counts[(gene, tid, codon_idx)] += 1
                q["valid"] += 1
            bam.close()

            emitted = 0
            for (gene, tid, ci), n in sorted(counts.items()):
                seq = cdss[sp].get((gene, tid), "")
                cseq = seq[3 * ci:3 * ci + 6]
                if len(cseq) < 6:
                    continue
                if cseq[:3] not in CODON_TABLE or cseq[3:6] not in CODON_TABLE:
                    continue
                if CODON_TABLE[cseq[:3]] == "*" or CODON_TABLE[cseq[3:6]] == "*":
                    continue
                writer.writerow({
                    "Species": SPECIES_FULL[sp], "Dataset_ID": r["Dataset_ID"],
                    "Sample_ID": run, "Gene_ID": gene, "Transcript_ID": tid,
                    "Codon_Position": ci, "Codon_Sequence": cseq,
                    "Amino_Acid": CODON_TABLE[cseq[:3]] + "_" + CODON_TABLE[cseq[3:6]],
                    "Psite_Count": n, "Condition": CONDITION_MAP[run],
                })
                sparsity_count[cseq] += n
                sparsity_genes[cseq].add(gene)
                emitted += 1

            qc_rows.append({
                "Species": SPECIES_FULL[sp], "Dataset_ID": r["Dataset_ID"],
                "Run": run, "Total_Reads": q["total"], "Valid_Psites": q["valid"],
                "No_Offset_Length": q["no_offset"], "No_CDS_Segment": q["no_segment"],
                "Ambiguous_Gene": q["ambiguous"], "Out_Of_Range": q["out_of_range"],
                "Codons_Emitted": emitted,
                "N_Lengths_Used": len(offs),
            })
            print(f"{run}: valid={q['valid']} emitted={emitted} ambiguous={q['ambiguous']}", flush=True)

    with Path(args.qc_report).open("w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(qc_rows[0].keys()))
        w.writeheader(); w.writerows(qc_rows)

    with Path(args.sparsity_report).open("w", encoding="utf-8", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["Codon_Sequence", "Total_Psite_Count", "NonZero_Genes",
                    "MinCount_20", "MinGenes_10", "Pass_Prethreshold"])
        for cseq in sorted(sparsity_count):
            n = sparsity_count[cseq]
            ng = len(sparsity_genes[cseq])
            c20, g10 = n >= 20, ng >= 10
            w.writerow([cseq, n, ng, int(c20), int(g10), int(c20 and g10)])

    n_fail = sum(1 for q in qc_rows if q["Valid_Psites"] == 0 or q["Codons_Emitted"] == 0)
    print(f"COUNT_RESULT={'PASS' if n_fail == 0 else 'FAIL'} "
          f"runs={len(runs)} failed={n_fail}", flush=True)
    sys.exit(0 if n_fail == 0 else 1)


if __name__ == "__main__":
    main()
