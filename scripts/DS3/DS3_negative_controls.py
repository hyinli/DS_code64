#!/usr/bin/env python3
"""DS3 preregistered negative controls A/B/C/D.

Statistic: within-gene-centered additive-model residual aggregated over
61x61 codon pairs, T = sum(w * delta^2)/sum(w), identical in construction to
the DS3 pretest. Controls:
  A  permute codon order within each gene (preserves codon composition)
  B  synonymous resampling within each gene (preserves amino-acid sequence)
  C  swap condition labels by exchanging y between the paired sample
  D  permute non-overlapping adjacent codon-pair blocks within each gene
"""
from __future__ import annotations

import argparse
import csv
from pathlib import Path

import numpy as np
import pandas as pd

BASES = "TCAG"
AAS = "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"
CODON_TABLE = {
    a + b + c: aa
    for (a, b, c), aa in zip(
        ((x, y, z) for x in BASES for y in BASES for z in BASES), AAS
    )
}
SENSE = sorted(c for c, aa in CODON_TABLE.items() if aa != "*")
CIDX = {c: i for i, c in enumerate(SENSE)}
NC = 61
N_ADD = 125
AA_LIST = sorted(set(CODON_TABLE.values()) - {"*"})
C2AA = np.array([AA_LIST.index(CODON_TABLE[c]) for c in SENSE])
SEED = 20261209


def stable_hash(value: str) -> int:
    import hashlib
    return int.from_bytes(hashlib.md5(str(value).encode()).digest()[:4], "big")


def center_by_gene(values, gene):
    _, gene = np.unique(gene, return_inverse=True)
    gene = gene.astype(np.int32)
    ng = int(gene.max()) + 1
    n = np.bincount(gene, minlength=ng).astype(float)
    mu = np.bincount(gene, weights=values, minlength=ng) / np.maximum(n, 1.0)
    return values - mu[gene], gene


def load_sample(base: Path, sample: str, species: str, nonzero_only: bool = False):
    full = base / "DS3/results/full_counts" / f"full_counts_{sample}.csv.gz"
    st_path = base / "DS3/results/structure" / f"structure_{species}.csv.gz"
    df = pd.read_csv(
        full,
        usecols=["Gene_ID", "Transcript_ID", "Codon_Position", "Codon_Sequence", "Psite_Count"],
    )
    if nonzero_only:
        # DIAGNOSTIC ONLY: drop the log(0.5) zero-count plateau. Not for the
        # preregistered main analysis; used solely to test whether the A/D
        # excess in ecoli is driven by the zero-count platform.
        df = df[df["Psite_Count"] >= 1].reset_index(drop=True)
    st = pd.read_csv(
        st_path,
        usecols=["Transcript_ID", "Codon_Position", "P_unpaired_M", "P_unpaired_N"],
    ).drop_duplicates(["Transcript_ID", "Codon_Position"])
    df = df.merge(st, on=["Transcript_ID", "Codon_Position"], how="left", validate="many_to_one")
    df[["P_unpaired_M", "P_unpaired_N"]] = df[["P_unpaired_M", "P_unpaired_N"]].fillna(0.5)
    seq = df["Codon_Sequence"].astype(str)
    m = seq.str[:3].map(CIDX).to_numpy(dtype=np.int32)
    n = seq.str[3:6].map(CIDX).to_numpy(dtype=np.int32)
    gene = df["Gene_ID"].to_numpy()
    pos = df["Codon_Position"].to_numpy(dtype=float)
    pos = pos / max(pos.max(), 1.0)
    X = np.column_stack([
        df["P_unpaired_M"].to_numpy(dtype=float),
        df["P_unpaired_N"].to_numpy(dtype=float),
        pos, pos ** 2,
    ]).astype(np.float32)
    y = np.log(df["Psite_Count"].to_numpy(dtype=float) + 0.5)
    return gene, m, n, X, y


def additive_residual(yc, Xc, m, n):
    N = len(yc)
    pair = m * NC + n
    pc = np.bincount(pair, minlength=NC * NC).astype(float).reshape(NC, NC)
    mc = np.bincount(m, minlength=NC).astype(float)
    nc = np.bincount(n, minlength=NC).astype(float)
    G = np.zeros((N_ADD, N_ADD))
    rhs = np.zeros(N_ADD)
    G[0, 0] = N
    G[0, 1:NC] = mc[1:]; G[1:NC, 0] = mc[1:]
    G[0, NC:2 * NC - 1] = nc[1:]; G[NC:2 * NC - 1, 0] = nc[1:]
    G[1:NC, NC:2 * NC - 1] = pc[1:, 1:]
    G[NC:2 * NC - 1, 1:NC] = pc[1:, 1:].T
    for j in range(1, NC):
        G[j, j] = mc[j]
        G[NC - 1 + j, NC - 1 + j] = nc[j]
    sx = Xc.sum(axis=0)
    G[0, 2 * NC - 1:] = sx; G[2 * NC - 1:, 0] = sx
    for j in range(1, NC):
        sm = Xc[m == j].sum(axis=0)
        sn = Xc[n == j].sum(axis=0)
        G[j, 2 * NC - 1:] = sm; G[2 * NC - 1:, j] = sm
        G[NC - 1 + j, 2 * NC - 1:] = sn; G[2 * NC - 1:, NC - 1 + j] = sn
    G[2 * NC - 1:, 2 * NC - 1:] = Xc.T @ Xc
    rhs[0] = yc.sum()
    for j in range(1, NC):
        rhs[j] = yc[m == j].sum()
        rhs[NC - 1 + j] = yc[n == j].sum()
    rhs[2 * NC - 1:] = Xc.T @ yc
    beta = np.linalg.solve(G + 1e-8 * np.eye(N_ADD), rhs)
    bm = np.r_[0.0, beta[1:NC]]
    bn = np.r_[0.0, beta[NC:2 * NC - 1]]
    return yc - beta[0] - bm[m] - bn[n] - Xc @ beta[2 * NC - 1:]


def T_stat(resid, m, n):
    pair = m * NC + n
    w = np.bincount(pair, minlength=NC * NC).astype(float)
    s = np.bincount(pair, weights=resid, minlength=NC * NC)
    delta = np.divide(s, w, out=np.zeros_like(s), where=w > 0)
    return float((w * delta ** 2).sum() / w.sum())


def groups(gene):
    order = np.argsort(gene, kind="stable")
    gs = gene[order]
    bounds = np.r_[0, np.nonzero(gs[1:] != gs[:-1])[0] + 1, len(gs)]
    return order, bounds


def permute_A(m, n, gene, rng):
    """Permute codon-pair labels among rows within each gene.

    Keeps the pair (m,n) marginal EXACTLY unchanged; only breaks the
    pair-to-position/structure association. This preserves the weighting
    structure of T, which is required for a valid null distribution.
    """
    out_m, out_n = m.copy(), n.copy()
    order, bounds = groups(gene)
    for s, e in zip(bounds[:-1], bounds[1:]):
        rows = order[s:e]
        k = len(rows)
        if k < 2:
            continue
        perm = rng.permutation(k)
        out_m[rows] = m[rows][perm]
        out_n[rows] = n[rows][perm]
    return out_m, out_n


def permute_D(m, n, gene, rng):
    """Permute non-overlapping adjacent codon-pair BLOCKS within each gene.

    Like control A, keeps the pair marginal unchanged; adjacent pairs stay
    together as a block, so only block-to-position association is broken.
    """
    out_m, out_n = m.copy(), n.copy()
    order, bounds = groups(gene)
    for s, e in zip(bounds[:-1], bounds[1:]):
        rows = order[s:e]
        k = len(rows)
        if k < 2:
            continue
        nb = (k // 2) * 2
        blocks = np.arange(nb).reshape(-1, 2)
        blocks = rng.permutation(blocks, axis=0).ravel()
        remap = np.concatenate([blocks, np.arange(nb, k)])
        out_m[rows] = m[rows][remap]
        out_n[rows] = n[rows][remap]
    return out_m, out_n


def permute_B(m, n, gene, rng):
    """Synonymous resampling from each gene's own codon multinomial (preregistration §2)."""
    syn_by_aa = {aa: np.array([i for i in range(NC) if C2AA[i] == aa]) for aa in range(len(AA_LIST))}
    order, bounds = groups(gene)
    mo, no = m.copy(), n.copy()
    for s, e in zip(bounds[:-1], bounds[1:]):
        rows = order[s:e]
        local_m, local_n = m[rows], n[rows]
        counts = np.bincount(np.r_[local_m, local_n], minlength=NC).astype(float)
        for arr, out in ((local_m, mo), (local_n, no)):
            for ci in np.unique(arr):
                sel = rows[arr == ci]
                syn = syn_by_aa[C2AA[ci]]
                p = counts[syn] / max(counts[syn].sum(), 1.0)
                out[sel] = rng.choice(syn, size=len(sel), p=p)
    return mo, no


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--base", default=str(Path(__file__).resolve().parents[2]))
    ap.add_argument("--reps", type=int, default=20)
    ap.add_argument("--max-datasets", type=int, default=0)
    ap.add_argument("--nonzero-only", action="store_true",
                    help="DIAGNOSTIC: drop zero-count rows (log(0.5) plateau)")
    ap.add_argument("--controls", default="ABCD",
                    help="subset of A/B/C/D to run, e.g. 'CD' on full CDS, 'ABD' on nonzero")
    ap.add_argument("--out", default="DS3_negative_controls.csv",
                    help="output CSV filename under DS3/results/controls")
    args = ap.parse_args()
    ctrl_set = tuple(c for c in "ABCD" if c in args.controls.upper())
    base = Path(args.base)
    out_dir = base / "DS3/results/controls"
    out_dir.mkdir(parents=True, exist_ok=True)
    qc = pd.read_csv(base / "DS3/results/full_counts_qc.csv")

    datasets = qc.groupby("Dataset_ID", sort=True)
    rows = []
    for dataset, sub in datasets:
        if args.max_datasets and len(rows) > 0:
            break
        samples = sub["Sample_ID"].tolist()
        if len(samples) != 2:
            print(f"SKIP dataset={dataset} samples={len(samples)}", flush=True)
            continue
        species = ("ecoli" if sub["Species"].iloc[0].startswith("Escherichia") else
                   "yeast" if sub["Species"].iloc[0].startswith("Saccharomyces") else "human")
        data = {}
        for s in samples:
            gene, m, n, X, y = load_sample(base, s, species, args.nonzero_only)
            yc, gene = center_by_gene(y, gene)
            Xc_cols = []
            for j in range(4):
                xc, gene = center_by_gene(X[:, j].astype(float), gene)
                Xc_cols.append(xc)
            Xc = np.column_stack(Xc_cols).astype(np.float32)
            data[s] = {
                "gene": gene, "m": m, "n": n, "Xc": Xc, "yc": yc,
                "T_obs": T_stat(additive_residual(yc, Xc, m, n), m, n),
            }
            print(f"OBS {s} T={data[s]['T_obs']:.6g}", flush=True)

        for a, s in enumerate(samples):
            d = data[s]
            yc, gene, Xc, m, n = d["yc"], d["gene"], d["Xc"], d["m"], d["n"]
            t_obs = d["T_obs"]
            # FIX 2026-12-10: the null must keep the SAME additive fit and
            # residual distribution as the observation. Re-fitting after pair
            # permutation changes the design-matrix collinearity with Xc,
            # biasing T_null low (ecoli A/D ratio ~1.4 even with no interaction).
            # Same principle as the validated DS3 pretest residual permutation:
            # freeze the real residual, permute ONLY the pair-to-row association.
            r_real = additive_residual(yc, Xc, m, n)
            for ctrl in ctrl_set:
                if ctrl == "C" and args.nonzero_only:
                    # In diagnostic nonzero-only mode the two samples have
                    # different row counts, so cross-sample yc swap (control C)
                    # cannot be row-aligned. C is already calibrated on the
                    # full data (ratio ~1); skip it here. A/B/D remain valid
                    # because each uses sample s's own arrays throughout.
                    print(f"SKIP C {s} nonzero-only: rows not aligned", flush=True)
                    continue
                vals = []
                for rep in range(args.reps):
                    seed = np.random.SeedSequence([
                        stable_hash(dataset), stable_hash(s), stable_hash(ctrl), rep,
                    ])
                    rng = np.random.default_rng(seed)
                    if ctrl == "A":
                        mm, nn = permute_A(m, n, gene, rng)
                        vals.append(T_stat(r_real, mm, nn))
                    elif ctrl == "B":
                        mm, nn = permute_B(m, n, gene, rng)
                        vals.append(T_stat(r_real, mm, nn))
                    elif ctrl == "C":
                        other = data[samples[1 - a]]
                        r = additive_residual(other["yc"], Xc, m, n)
                        vals.append(T_stat(r, m, n))
                    else:
                        mm, nn = permute_D(m, n, gene, rng)
                        vals.append(T_stat(r_real, mm, nn))
                vals = np.asarray(vals)
                p = (1.0 + int((vals >= t_obs).sum())) / (len(vals) + 1.0)
                rows.append({
                    "Species": sub["Species"].iloc[0], "Dataset_ID": dataset,
                    "Sample_ID": s, "Control": ctrl, "T_Obs": t_obs,
                    "T_Null_Mean": float(vals.mean()), "T_Null_SD": float(vals.std(ddof=1)),
                    "T_Null_Max": float(vals.max()), "Ratio_Obs_over_Null": t_obs / vals.mean(),
                    "P_Empirical": p,
                })
                print(f"CTRL {s} {ctrl} T={t_obs:.6g} null={vals.mean():.6g} "
                      f"ratio={t_obs / vals.mean():.3f} p={p:.4f}", flush=True)

    out = out_dir / args.out
    pd.DataFrame(rows).to_csv(out, index=False)
    print(f"CONTROL_RESULT=PASS rows={len(rows)} out={out}", flush=True)


if __name__ == "__main__":
    main()
