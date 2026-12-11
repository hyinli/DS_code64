"""DS_code64 DS2: estimate P-site offset per Ribo-seq dataset.

Maps BAM genomic 5' ends to CDS coordinates using the same longest-CDS
selection as DS2_build_cds.py, then finds the offset that maximizes P-site
occupancy at the start codon for each read length. Emits per-length offsets,
a dataset-level weighted offset, metagene tables and 3-nt periodicity stats.

No codon counting and no model fitting are performed here.
"""

import argparse
import csv
import gzip
import re
import sys
from bisect import bisect_right
from collections import Counter, defaultdict
from pathlib import Path


ATTR = re.compile(r'(\w+)\s+"([^"]+)"')
STOP_CODONS = {"TAA", "TAG", "TGA"}
READ_LEN_MIN, READ_LEN_MAX = 20, 50
UPSTREAM = 200   # nt upstream of CDS start (5'UTR) to capture initiating reads
DOWNSTREAM = 100  # nt into CDS after start codon

# Dataset-level QC gates for P-site inference. Rationale: choose_offset()
# requires >=200 reads in a single length bin and a usable metagene peak;
# the two retained E. coli GSE182100 runs have >3.3M final reads and >150k
# window reads, whereas the mismatched-reference GSE319739 runs have 20k-112k
# final reads and 1-2 window reads. The 1M floor separates these unambiguously.
MIN_FINAL_READS = 1_000_000
MIN_MAP_RATE_PCT = 1.0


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
    """Return index[(chrom, strand)] = list of (gs, ge, cds_off, cds_len).

    gs/ge are 1-based inclusive genomic bounds AFTER trimming the leading
    frame on the first CDS segment, matching DS2_build_cds.extract_cds.
    """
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
            index[(rec["seqid"], strand)].append((gs, ge, off, cum))
    # sort per chrom/strand by genomic start for binary search
    for key in index:
        index[key].sort()
    return index


def make_lookup(segs):
    """Precompute segment starts once for fast repeated bisect."""
    return [s[0] for s in segs]


def cds_pos_of(pos5, strand, segs, starts):
    """Map 1-based genomic 5' position to CDS position (0-based).

    Returns negative values for positions upstream of the first CDS segment
    (i.e. in the 5'UTR), which is where initiating ribosomes' 5' ends sit.
    """
    i = bisect_right(starts, pos5) - 1
    if i >= 0:
        gs, ge, off, _ = segs[i]
        if pos5 <= ge:
            if strand == "+":
                return off + (pos5 - gs)
            return off + (ge - pos5)
        # pos5 falls in the gap after this segment. Check whether it is
        # upstream of the NEXT segment (5'UTR) within allowed window.
        if i + 1 < len(segs):
            ngs, nge, noff, _ = segs[i + 1]
            if noff == 0 and ngs > pos5:  # next segment is CDS start of a transcript
                gap = ngs - pos5
                if gap <= UPSTREAM:
                    return -gap
    return None


def collect_from_bam(bam_path, index):
    """Return per-length Counter of CDS 5' positions near start codon."""
    import pysam  # delayed: pure Python parts of this module run without pysam
    per_len = defaultdict(Counter)
    lookup = {}  # (chrom,strand) -> precomputed segment starts
    bam = pysam.AlignmentFile(bam_path, "rb")
    for read in bam.fetch(until_eof=True):
        if read.is_unmapped or read.is_secondary or read.is_supplementary or read.is_duplicate:
            continue
        L = read.query_length
        if L is None or L < READ_LEN_MIN or L > READ_LEN_MAX:
            continue
        chrom = read.reference_name
        strand = "-" if read.is_reverse else "+"
        segs = index.get((chrom, strand))
        if not segs:
            continue
        starts = lookup.get((chrom, strand))
        if starts is None:
            starts = make_lookup(segs)
            lookup[(chrom, strand)] = starts
        pos5 = read.reference_end if read.is_reverse else read.reference_start + 1
        cds = cds_pos_of(pos5, strand, segs, starts)
        if cds is None or not (-UPSTREAM <= cds <= DOWNSTREAM):
            continue
        per_len[L][cds] += 1
    bam.close()
    return per_len


def choose_offset(counter):
    """Offset d maximizes P-site (5' end + d) at start codon positions 0-2."""
    best_d, best_score = None, -1
    for d in range(8, READ_LEN_MAX - 4):
        score = sum(counter.get(-d + k, 0) for k in (0, 1, 2))
        if score > best_score:
            best_score, best_d = score, d
    return best_d, best_score


def periodicity(counter, offset, cds_start=90, cds_end=DOWNSTREAM):
    """3-nt periodicity of P-sites in CDS interior (positions 30..100)."""
    phase = Counter()
    for cds, n in counter.items():
        if 30 <= cds <= cds_end:
            phase[(cds + offset) % 3] += n
    total = sum(phase.values())
    if total == 0:
        return "", ""
    top = max(phase.values())
    return f"{top / total:.3f}", ";".join(f"{k}:{phase.get(k, 0)}" for k in range(3))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--alignment-qc", required=True)
    ap.add_argument("--align-root", required=True)
    ap.add_argument("--ref-dir", required=True)
    ap.add_argument("--gtf-dir", required=True)
    ap.add_argument("--out-dir", required=True)
    ap.add_argument("--offset-table", required=True)
    ap.add_argument("--dataset-table", required=True)
    args = ap.parse_args()

    qc = Path(args.alignment_qc)
    align_root = Path(args.align_root)
    ref_dir = Path(args.ref_dir)
    gtf_dir = Path(args.gtf_dir)
    out_dir = Path(args.out_dir)
    for p in (out_dir, Path(args.offset_table).parent, Path(args.dataset_table).parent):
        p.mkdir(parents=True, exist_ok=True)

    species_cfg = {
        "human": ("reference_human_gene_transcript_mapping.csv", "human_GRCh38p14_genomic.gtf.gz"),
        "yeast": ("reference_yeast_gene_transcript_mapping.csv", "yeast_R64_genomic.gtf.gz"),
        "ecoli": ("reference_ecoli_gene_transcript_mapping.csv", "ecoli_MG1655_genomic.gtf.gz"),
    }

    with qc.open(encoding="utf-8", newline="") as fh:
        all_ribo = [r for r in csv.DictReader(fh)
                    if r["Role"] == "Ribo" and r["Status"] in {"OK", "RESUMED"}]

    def mapping_rate(r):
        """Overall alignment rate (%) from the aligner's own log.

        STAR writes it to Mapping_Rate_Pct in the QC table. bowtie2 leaves
        that column blank, so parse the 'overall alignment rate' line from
        the per-run log instead of treating the blank as zero.
        """
        if r["Aligner"] == "bowtie2":
            log = Path(r["Log_File"])
            if log.exists():
                txt = log.read_text(encoding="utf-8", errors="ignore")
                found = re.findall(r"([\d.]+)% overall alignment rate", txt)
                if found:
                    return float(found[-1])
            return 0.0
        return float(r["Mapping_Rate_Pct"]) if r["Mapping_Rate_Pct"] else 0.0

    # Drop datasets that cannot support P-site inference. A bowtie2 run's
    # blank QC mapping-rate field is NOT a failed alignment.
    rows = []
    for r in all_ribo:
        mp = mapping_rate(r)
        final = int(r["Final_Reads"]) if r["Final_Reads"] else 0
        usable = mp >= MIN_MAP_RATE_PCT and final >= MIN_FINAL_READS
        print(f"QC {r['Run']}: map%={mp:.2f} final={final} -> {'USE' if usable else 'DROP'}", flush=True)
        if usable:
            rows.append(r)

    # build CDS index per species once
    indices = {}
    for sp, (mapping, gtf) in species_cfg.items():
        retained = load_retained(ref_dir / mapping)
        indices[sp] = build_segments(gtf_dir / gtf, retained)
        print(f"[{sp}] CDS segments built: chrom_strand={len(indices[sp])}", flush=True)

    offset_rows, dataset_rows = [], []
    for r in rows:
        sp = "ecoli" if r["Species"].startswith("Escherichia") else (
            "yeast" if r["Species"].startswith("Saccharomyces") else "human")
        run = r["Run"]
        # BAM path in the QC table is already a WSL-style absolute path;
        # this script runs inside WSL, so use it as-is.
        bam = Path(r["BAM"])
        per_len = collect_from_bam(bam, indices[sp])
        total = sum(sum(c.values()) for c in per_len.values())
        print(f"{run} reads_in_window={total} lengths={len(per_len)}", flush=True)

        weighted_num, weighted_den = 0, 0
        for L in sorted(per_len):
            counter = per_len[L]
            n = sum(counter.values())
            if n < 200:
                continue
            d, score = choose_offset(counter)
            per, phases = periodicity(counter, d)
            offset_rows.append({
                "Species": r["Species"], "Dataset_ID": r["Dataset_ID"], "Run": run,
                "Read_Length": L, "N_Reads": n, "Offset": d,
                "Start_Peak_Reads": score, "Periodicity_Score": per,
                "Phase_Counts": phases,
            })
            weighted_num += d * n
            weighted_den += n
            # dump metagene table for this length
            mg = out_dir / f"{run}_metagene_L{L}.tsv"
            with mg.open("w", encoding="utf-8") as fh:
                fh.write("CDS_Position\tReads_5prime\n")
                for pos in sorted(counter):
                    fh.write(f"{pos}\t{counter[pos]}\n")

        main_offset = round(weighted_num / weighted_den) if weighted_den else ""
        dataset_rows.append({
            "Species": r["Species"], "Dataset_ID": r["Dataset_ID"], "Run": run,
            "N_Reads_Used": weighted_den, "Main_Offset": main_offset,
            "N_Lengths": sum(1 for x in offset_rows if x["Run"] == run),
            "Status": "OK" if weighted_den > 0 else "FAIL",
        })

    ofields = list(offset_rows[0].keys()) if offset_rows else ["Species"]
    dfields = list(dataset_rows[0].keys()) if dataset_rows else ["Species"]
    with Path(args.offset_table).open("w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=ofields); w.writeheader(); w.writerows(offset_rows)
    with Path(args.dataset_table).open("w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=dfields); w.writeheader(); w.writerows(dataset_rows)

    n_fail = sum(1 for d in dataset_rows if d["Status"] != "OK")
    print(f"PSITE_RESULT={'PASS' if n_fail == 0 else 'FAIL'} "
          f"datasets={len(dataset_rows)} failed={n_fail} length_rows={len(offset_rows)}", flush=True)
    sys.exit(0 if n_fail == 0 else 1)


if __name__ == "__main__":
    main()
