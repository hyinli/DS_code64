"""DS2: diagnose why one Ribo BAM yields few P-site window reads.

Reports read-length distribution and how many reads reach the CDS start
window, at several length caps. Does not modify any result file.
"""

import argparse
import sys
from collections import Counter
from pathlib import Path

import pysam

sys.path.insert(0, str(Path(__file__).resolve().parent))
from DS2_p_site_offset import (  # noqa: E402
    DOWNSTREAM, UPSTREAM, build_segments, cds_pos_of, load_retained, make_lookup,
)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--bam", required=True)
    ap.add_argument("--gtf", required=True)
    ap.add_argument("--mapping", required=True)
    args = ap.parse_args()

    retained = load_retained(Path(args.mapping))
    index = build_segments(Path(args.gtf), retained)
    lookup = {k: make_lookup(v) for k, v in index.items()}

    lens, cds_hit, win = Counter(), Counter(), Counter()
    total = kept = no_seg = 0
    bam = pysam.AlignmentFile(args.bam, "rb")
    for read in bam.fetch(until_eof=True):
        total += 1
        if read.is_unmapped or read.is_secondary or read.is_supplementary or read.is_duplicate:
            continue
        kept += 1
        L = read.query_length
        if not L:
            continue
        lens[L] += 1
        strand = "-" if read.is_reverse else "+"
        key = (read.reference_name, strand)
        segs = index.get(key)
        if not segs:
            no_seg += 1
            continue
        starts = lookup[key]
        pos5 = read.reference_end if read.is_reverse else read.reference_start + 1
        c = cds_pos_of(pos5, strand, segs, starts)
        if c is None:
            continue
        cds_hit[L] += 1
        if -UPSTREAM <= c <= DOWNSTREAM:
            win[L] += 1
    bam.close()

    print(f"TOTAL_READS={total} KEPT={kept} NO_CDS_SEGMENT={no_seg}")
    print("LENGTH_DIST " + " ".join(f"{k}:{lens[k]}" for k in sorted(lens)))
    for lo, hi in [(20, 50), (20, 80), (20, 120), (20, 500)]:
        n = sum(v for k, v in win.items() if lo <= k <= hi)
        print(f"WINDOW_{lo}_{hi}={n}")
    print(f"CDS_HIT_TOTAL={sum(cds_hit.values())}")
    print("WINDOW_BY_LENGTH " + " ".join(f"{k}:{win[k]}" for k in sorted(win)))


if __name__ == "__main__":
    main()
