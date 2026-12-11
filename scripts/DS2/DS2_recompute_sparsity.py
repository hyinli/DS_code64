"""DS2: recompute pair sparsity from the count table without re-reading BAMs.

NonZero_Genes uses unique Gene_ID (not gene x dataset), matching the
pre-registered criterion: >=10 genes with nonzero observation.
"""

import os
import csv
import sys
from collections import Counter, defaultdict
from pathlib import Path

BASE = Path(os.environ.get("DS_CODE64_ROOT", ".")) / "DS2"


def main():
    src = BASE / "counts/per_codon_psite_counts.csv"
    out = BASE / "counts/pair_sparsity.csv"
    count = Counter()
    genes = defaultdict(set)
    with src.open(encoding="utf-8", newline="") as fh:
        for r in csv.DictReader(fh):
            cseq = r["Codon_Sequence"]
            n = int(r["Psite_Count"])
            count[cseq] += n
            genes[cseq].add(r["Gene_ID"])

    with out.open("w", encoding="utf-8", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["Codon_Sequence", "Total_Psite_Count", "NonZero_Genes",
                    "MinCount_20", "MinGenes_10", "Pass_Prethreshold"])
        for cseq in sorted(count):
            n, ng = count[cseq], len(genes[cseq])
            c20, g10 = n >= 20, ng >= 10
            w.writerow([cseq, n, ng, int(c20), int(g10), int(c20 and g10)])

    total = len(count)
    passed = sum(1 for c in count if count[c] >= 20 and len(genes[c]) >= 10)
    print(f"SPARSITY_RESULT: pairs={total} pass_prethreshold={passed} "
          f"unique_genes={len({g for gs in genes.values() for g in gs})}", flush=True)


if __name__ == "__main__":
    main()
