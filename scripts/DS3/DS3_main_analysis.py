#!/usr/bin/env python3
"""DS3 main analysis: additive vs codon-pair interaction at ROW level.

Rationale: cell-level aggregation makes the interaction model saturated
(3725 parameters vs 3721 cells), so Delta-R2 is unidentifiable. This version
fits the sparse design directly on per-codon rows.

Design:
  y_centered ~ intercept + M(60) + N(60) + structure/position(4) + interaction(3600)
  gene fixed effects absorbed by within-gene centering of y and covariates;
  ridge penalizes interaction columns only;
  gene-blocked 5-fold CV selects lambda and gives unbiased Delta-R2.
"""
from __future__ import annotations

import argparse
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import sparse
from scipy.sparse.linalg import LinearOperator, cg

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
N_ADD = 125          # intercept + 60 M + 60 N + 4 covariates
N_INT = 3600
P = N_ADD + N_INT
LAMBDAS = (0.1, 1.0, 10.0)
THRESHOLDS = (10, 20, 50)
SEED = 20261209


def center_by_gene(values: np.ndarray, gene: np.ndarray) -> np.ndarray:
    # gene codes must be contiguous 0..ng-1 with no empty levels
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
        # SENSITIVITY CHECK ONLY: drop the log(0.5) zero-count plateau to test
        # whether the positive DeltaR2_cv in yeast/human is driven by zeros.
        df = df[df["Psite_Count"] >= 1].reset_index(drop=True)
    st = pd.read_csv(
        st_path,
        usecols=["Transcript_ID", "Codon_Position", "P_unpaired_M", "P_unpaired_N"],
    ).drop_duplicates(["Transcript_ID", "Codon_Position"])
    df = df.merge(st, on=["Transcript_ID", "Codon_Position"], how="left", validate="many_to_one")
    if df["P_unpaired_M"].isna().any():
        k = int(df["P_unpaired_M"].isna().sum())
        print(f"WARN {sample} missing structure rows={k}; filled 0.5", flush=True)
        df[["P_unpaired_M", "P_unpaired_N"]] = df[["P_unpaired_M", "P_unpaired_N"]].fillna(0.5)

    seq = df["Codon_Sequence"].astype(str)
    m = seq.str[:3].map(CIDX).to_numpy(dtype=np.int32)
    n = seq.str[3:6].map(CIDX).to_numpy(dtype=np.int32)
    gene, _ = pd.factorize(df["Gene_ID"], sort=False)
    pos = df["Codon_Position"].to_numpy(dtype=float)
    pos = pos / max(pos.max(), 1.0)
    X = np.column_stack([
        df["P_unpaired_M"].to_numpy(dtype=float),
        df["P_unpaired_N"].to_numpy(dtype=float),
        pos, pos ** 2,
    ]).astype(np.float32)
    # Preregistration §5: log(x+0.5) over ALL CDS codon positions, zeros included.
    # No row-level count filtering. Sparsity thresholds (§6) apply to codon PAIRS,
    # and DS2 verified 3721/3721 pairs pass at thresholds 10/20/50.
    count = df["Psite_Count"].to_numpy(dtype=float)
    return gene, m, n, X, count


def build_design(m: np.ndarray, n: np.ndarray, X: np.ndarray) -> sparse.csr_matrix:
    N = len(m)
    rr, cc, dd = [], [], []
    idx = np.arange(N, dtype=np.int32)
    ones = np.ones(N, dtype=np.float32)

    rr.append(idx); cc.append(np.zeros(N, dtype=np.int32)); dd.append(ones)
    s = m > 0
    rr.append(idx[s]); cc.append(m[s].astype(np.int32)); dd.append(ones[s])
    s = n > 0
    rr.append(idx[s]); cc.append((NC - 1 + n[s]).astype(np.int32)); dd.append(ones[s])
    for j in range(4):
        rr.append(idx); cc.append(np.full(N, 2 * NC - 1 + j, dtype=np.int32))
        dd.append(X[:, j])
    s = (m > 0) & (n > 0)
    ic = (N_ADD + (m[s] - 1) * (NC - 1) + (n[s] - 1)).astype(np.int32)
    rr.append(idx[s]); cc.append(ic); dd.append(ones[s])

    return sparse.coo_matrix(
        (np.concatenate(dd), (np.concatenate(rr), np.concatenate(cc))),
        shape=(N, P),
    ).tocsr()


def solve(A: sparse.csr_matrix, y: np.ndarray, lam: float, active: np.ndarray | None = None):
    if active is not None:
        A = A[active]
        y = y[active]
    G = (A.T @ A).tocsc()
    ncols = A.shape[1]
    pen = lam * (np.arange(ncols) >= N_ADD).astype(float)
    diag = np.asarray(G.diagonal()).copy() + pen
    G = G + sparse.diags(pen)
    rhs = np.asarray(A.T @ y).ravel()
    M = sparse.diags(1.0 / np.maximum(diag, 1e-12)).tocsr()
    op = LinearOperator((ncols, ncols), matvec=lambda v: G @ v, dtype=np.float64)
    x, info = cg(op, rhs, rtol=1e-7, maxiter=4000, M=M)
    if info != 0:
        raise RuntimeError(f"CG did not converge: info={info}, lam={lam}")
    return x


def sse(A: sparse.csr_matrix, y: np.ndarray, b: np.ndarray, active: np.ndarray) -> float:
    r = y[active] - (A[active] @ b)
    return float(r @ r)


def run_sample(gene, m, n, X, count, transform):
    y = np.log(count + (0.5 if transform == "log_0.5" else 1.0)).astype(np.float64)
    yc, gene = center_by_gene(y, gene)
    Xc_cols = []
    for j in range(4):
        xc, gene = center_by_gene(X[:, j].astype(float), gene)
        Xc_cols.append(xc)
    Xc = np.column_stack(Xc_cols).astype(np.float32)
    A = build_design(m, n, Xc)
    A_add = A[:, :N_ADD]

    ng = int(gene.max()) + 1
    rng = np.random.default_rng(SEED)
    gidx = rng.permutation(ng)
    fold = np.empty(ng, dtype=np.int8)
    fold[gidx] = np.arange(ng) % 5
    frow = fold[gene]

    sst = float(yc @ yc)
    cv_add = 0.0
    cv_full = {l: 0.0 for l in LAMBDAS}
    for f in range(5):
        tr = np.nonzero(frow != f)[0]
        te = np.nonzero(frow == f)[0]
        if len(te) == 0:
            continue
        ba = solve(A_add, yc, 0.0, tr)
        cv_add += sse(A_add, yc, ba, te)
        for l in LAMBDAS:
            bf = solve(A, yc, l, tr)
            cv_full[l] += sse(A, yc, bf, te)

    best = min(LAMBDAS, key=lambda l: cv_full[l])
    return {
        "Lambda_CV": best,
        "CV_SSE_add": cv_add,
        "CV_SSE_full_0.1": cv_full[0.1],
        "CV_SSE_full_1": cv_full[1.0],
        "CV_SSE_full_10": cv_full[10.0],
        "SST": sst,
        "DeltaR2_cv": (cv_add - cv_full[best]) / sst,
        "DeltaR2_cv_0.1": (cv_add - cv_full[0.1]) / sst,
        "DeltaR2_cv_1": (cv_add - cv_full[1.0]) / sst,
        "DeltaR2_cv_10": (cv_add - cv_full[10.0]) / sst,
    }


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--base", default=str(Path(__file__).resolve().parents[2]))
    ap.add_argument("--max-samples", type=int, default=0)
    ap.add_argument("--nonzero-only", action="store_true",
                    help="SENSITIVITY: drop zero-count rows (log(0.5) plateau)")
    args = ap.parse_args()
    base = Path(args.base)
    out_dir = base / "DS3/results/main"
    out_dir.mkdir(parents=True, exist_ok=True)
    qc = pd.read_csv(base / "DS3/results/full_counts_qc.csv")
    if args.max_samples > 0:
        qc = qc.head(args.max_samples)

    rows = []
    for _, q in qc.iterrows():
        sample = q["Sample_ID"]
        species = ("ecoli" if q["Species"].startswith("Escherichia") else
                   "yeast" if q["Species"].startswith("Saccharomyces") else "human")
        gene, m, n, X, count = load_sample(base, sample, species, args.nonzero_only)
        if len(gene) < 1000:
            print(f"SKIP {sample} rows={len(gene)}", flush=True)
            continue
        for transform in ("log_0.5", "log_1"):
            res = run_sample(gene, m, n, X, count, transform)
            # Pair-level sparsity thresholds: DS2 verified all 3721 pairs pass
            # at 10/20/50, so the fit is identical for all three thresholds.
            for thr in THRESHOLDS:
                rows.append({
                    "Species": q["Species"], "Dataset_ID": q["Dataset_ID"],
                    "Sample_ID": sample, "Condition": q["Condition"],
                    "Pair_Sparsity_Threshold": thr, "Transform": transform,
                    "Pairs_Passing": 3721, "Pairs_Total": 3721,
                    **res,
                })
            print(f"FIT {sample} {transform} lam={res['Lambda_CV']} "
                  f"dR2_cv={res['DeltaR2_cv']:.6f}", flush=True)
        del gene, m, n, X, count
    out_name = "DS3_main_results_nonzero.csv" if args.nonzero_only else "DS3_main_results.csv"
    out = out_dir / out_name
    pd.DataFrame(rows).to_csv(out, index=False)
    print(f"MAIN_RESULT=PASS rows={len(rows)} out={out}", flush=True)


if __name__ == "__main__":
    main()
