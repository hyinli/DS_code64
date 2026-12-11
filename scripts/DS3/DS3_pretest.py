#!/usr/bin/env python3
"""DS3 pretest: aggregate non-additivity of adjacent codon pairs.

Diagnostic only. Produces no publishable effect sizes. See DS3_pretest_plan.md.
Requires: numpy, pandas (ds_code64 environment).
"""
from __future__ import annotations

import argparse
import hashlib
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
NC = len(SENSE)                      # 61
NCELL = NC * NC                      # 3721
ROWS = (np.arange(NCELL) // NC).astype(int)
COLS = (np.arange(NCELL) % NC).astype(int)


def stable_hash(value: str) -> int:
    return int.from_bytes(hashlib.md5(str(value).encode("utf-8")).digest()[:4], "big")


def additive_stat(m: np.ndarray, n: np.ndarray, y: np.ndarray) -> tuple[float, float, int]:
    """Weighted mean squared residual after additive row+column fit on 61x61 cells."""
    cell = m.astype(np.int32) * NC + n.astype(np.int32)
    w = np.bincount(cell, minlength=NCELL).astype(float)
    sy = np.bincount(cell, weights=y, minlength=NCELL)
    idx = np.nonzero(w > 0)[0]
    if len(idx) < 130:
        return float("nan"), float("nan"), int(len(idx))
    ww = w[idx]
    mu = sy[idx] / ww
    root = np.sqrt(ww)
    A = np.zeros((len(idx), 1 + 2 * (NC - 1)), dtype=float)
    A[:, 0] = 1.0
    r, c = ROWS[idx], COLS[idx]
    ri = np.nonzero(r > 0)[0]
    ci = np.nonzero(c > 0)[0]
    A[ri, r[ri]] = 1.0
    A[ci, NC - 1 + c[ci]] = 1.0
    beta, *_ = np.linalg.lstsq(A * root[:, None], mu * root, rcond=None)
    delta = mu - A @ beta
    T = float(np.sum(ww * delta ** 2) / np.sum(ww))
    large = ww >= 20
    maxd = float(np.max(np.abs(delta[large]))) if large.any() else float("nan")
    return T, maxd, int(len(idx))


def gene_groups(gene, pos):
    order = np.lexsort((pos, gene))
    gs = gene[order]
    cuts = np.r_[0, np.nonzero(gs[1:] != gs[:-1])[0] + 1, len(order)]
    return order, cuts


def additive_beta(m, n, y):
    """Return additive row/column coefficients (reference level 0) fitted on 61x61 cells."""
    cell = m.astype(np.int32) * NC + n.astype(np.int32)
    w = np.bincount(cell, minlength=NCELL).astype(float)
    sy = np.bincount(cell, weights=y, minlength=NCELL)
    idx = np.nonzero(w > 0)[0]
    root = np.sqrt(w[idx])
    A = np.zeros((len(idx), 1 + 2 * (NC - 1)), dtype=float)
    A[:, 0] = 1.0
    r, c = ROWS[idx], COLS[idx]
    ri, ci = np.nonzero(r > 0)[0], np.nonzero(c > 0)[0]
    A[ri, r[ri]] = 1.0
    A[ci, NC - 1 + c[ci]] = 1.0
    beta, *_ = np.linalg.lstsq(A * root[:, None], (sy[idx] / w[idx]) * root, rcond=None)
    return beta


def permute_residual(resid, gene, gene_hashes, pos, order, cuts, sp_h, ds_h, rep):
    """Permute additive-model residuals within gene, preserving main effects."""
    out = np.empty_like(resid)
    control = stable_hash("RESIDUAL_PERM")
    for s, e in zip(cuts[:-1], cuts[1:]):
        rows = order[s:e]
        seed = np.random.SeedSequence([
            sp_h, ds_h, int(gene_hashes[gene[rows[0]]]), control, rep,
        ])
        rng = np.random.default_rng(seed)
        out[rows] = rng.permutation(resid[rows])
    return out


def analyze(m, n, y, gene_str, pos, species, dataset, sample, reps):
    gene, uniques = pd.factorize(gene_str, sort=False)
    ng = int(gene.max()) + 1
    gene_hashes = np.array([stable_hash(str(x)) for x in uniques], dtype=np.uint32)
    gc = np.bincount(gene, minlength=ng).astype(float)
    gm = np.bincount(gene, weights=y, minlength=ng) / gc
    yc = y - gm[gene]
    t_obs, maxd_obs, ncell = additive_stat(m, n, yc)
    beta = additive_beta(m, n, yc)
    a = np.r_[0.0, beta[1:NC]]
    b = np.r_[0.0, beta[NC:2 * NC - 1]]
    fitted = beta[0] + a[m] + b[n]
    resid = yc - fitted
    order, cuts = gene_groups(gene, pos)
    sp_h, ds_h = stable_hash(species), stable_hash(dataset)
    nulls = []
    for rep in range(reps):
        rp = permute_residual(resid, gene, gene_hashes, pos, order, cuts, sp_h, ds_h, rep)
        y_null = fitted + rp
        gm_null = np.bincount(gene, weights=y_null, minlength=ng) / gc
        y_null = y_null - gm_null[gene]
        t_null, _, _ = additive_stat(m, n, y_null)
        nulls.append(t_null)
    nulls = np.asarray(nulls, dtype=float)
    ok = np.isfinite(nulls)
    nulls = nulls[ok]
    p_emp = (1.0 + int(np.sum(nulls >= t_obs))) / (len(nulls) + 1.0) if len(nulls) else float("nan")
    ratio = t_obs / float(np.mean(nulls)) if len(nulls) and np.isfinite(t_obs) else float("nan")
    signal = bool(p_emp <= 1.0 / (reps + 1) and ratio >= 1.2)
    return {
        "Species": species, "Dataset_ID": dataset, "Sample_ID": sample,
        "N_Obs": int(len(y)), "N_Cells_Observed": ncell,
        "T_Obs": t_obs, "MaxAbsDelta_Obs_w20": maxd_obs,
        "T_Null_Mean": float(np.mean(nulls)) if len(nulls) else float("nan"),
        "T_Null_SD": float(np.std(nulls, ddof=1)) if len(nulls) > 1 else float("nan"),
        "T_Null_Max": float(np.max(nulls)) if len(nulls) else float("nan"),
        "Ratio_Obs_over_Null": ratio, "P_Empirical": p_emp,
        "Sample_Signal": int(signal),
    }


def self_test(reps: int) -> bool:
    rng = np.random.default_rng(20261209)
    ngene, npos = 2000, 60
    gene = np.repeat(np.arange(ngene), npos)
    pos = np.tile(np.arange(npos), ngene)
    m = rng.integers(0, NC, size=len(gene), dtype=np.int8)
    n = rng.integers(0, NC, size=len(gene), dtype=np.int8)
    a = rng.normal(0, 0.3, NC)
    b = rng.normal(0, 0.2, NC)
    g = rng.normal(0, 1.0, ngene)
    noise = rng.normal(0, 0.2, len(gene))
    base = g[gene] + a[m] + b[n] + noise
    hit = ((m >= 0) & (m <= 3) & (n >= 4) & (n <= 7))
    y_on = np.log(np.exp(base + np.where(hit, 0.8, 0.0)) + 0.5)
    y_off = np.log(np.exp(base) + 0.5)
    r_on = analyze(m, n, y_on, gene.astype(str), pos, "SELF", "TEST", "ON", reps)
    r_off = analyze(m, n, y_off, gene.astype(str), pos, "SELF", "TEST", "OFF", reps)
    ok = r_on["Sample_Signal"] == 1 and r_off["Sample_Signal"] == 0
    print(f"SELFTEST_INTERACTION={'PASS' if r_on['Sample_Signal'] == 1 else 'FAIL'} "
          f"T={r_on['T_Obs']:.6g} null={r_on['T_Null_Mean']:.6g} "
          f"ratio={r_on['Ratio_Obs_over_Null']:.3f} p={r_on['P_Empirical']:.4f}", flush=True)
    print(f"SELFTEST_NULL={'PASS' if r_off['Sample_Signal'] == 0 else 'FAIL'} "
          f"T={r_off['T_Obs']:.6g} null={r_off['T_Null_Mean']:.6g} "
          f"ratio={r_off['Ratio_Obs_over_Null']:.3f} p={r_off['P_Empirical']:.4f}", flush=True)
    return ok


def load_samples(base: Path) -> dict:
    paths = [
        base / "DS2/counts/per_codon_psite_counts.csv",
        base / "DS2_extra/counts/per_codon_psite_counts.csv",
    ]
    store: dict = {}
    for path in paths:
        if not path.exists():
            print(f"MISSING {path}", flush=True)
            continue
        for chunk in pd.read_csv(path, chunksize=200_000):
            chunk = chunk.reset_index(drop=True)
            seq = chunk["Codon_Sequence"].astype(str)
            mf = seq.str[:3].map(CIDX).to_numpy(dtype=float)
            nf = seq.str[3:6].map(CIDX).to_numpy(dtype=float)
            if not (np.isfinite(mf).all() and np.isfinite(nf).all()):
                raise ValueError(f"Non-sense codon in {path}")
            m = mf.astype(np.int8)
            n = nf.astype(np.int8)
            y = np.log(chunk["Psite_Count"].to_numpy(dtype=float) + 0.5).astype(np.float32)
            pos = chunk["Codon_Position"].to_numpy(dtype=np.int32)
            for key, g in chunk.groupby(["Species", "Dataset_ID", "Sample_ID"], sort=False):
                if key not in store:
                    store[key] = {"m": [], "n": [], "y": [], "gene": [], "pos": []}
                sel = g.index.to_numpy()
                d = store[key]
                d["m"].append(m[sel]); d["n"].append(n[sel])
                d["y"].append(y[sel]); d["gene"].append(g["Gene_ID"].to_numpy())
                d["pos"].append(pos[sel])
        print(f"LOADED {path.name}", flush=True)
    return store


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--base", default=str(Path(__file__).resolve().parents[2]))
    ap.add_argument("--reps", type=int, default=20)
    ap.add_argument("--max-rows", type=int, default=0,
                    help="Smoke-test cap per sample; 0 = all rows. Never use for final judgement.")
    args = ap.parse_args()
    base = Path(args.base)
    out_dir = base / "DS3/results"
    out_dir.mkdir(parents=True, exist_ok=True)

    if not self_test(args.reps):
        print("PRETEST_RESULT=FAIL reason=SELFTEST_FAILED", flush=True)
        raise SystemExit(1)

    store = load_samples(base)
    if not store:
        print("PRETEST_RESULT=FAIL reason=NO_DATA", flush=True)
        raise SystemExit(1)
    rows = []
    for (species, dataset, sample), d in sorted(store.items(), key=lambda kv: kv[0]):
        m = np.concatenate(d["m"]); n = np.concatenate(d["n"])
        y = np.concatenate(d["y"]); gene = np.concatenate(d["gene"])
        pos = np.concatenate(d["pos"])
        if args.max_rows > 0:
            m, n, y, gene, pos = (x[:args.max_rows] for x in (m, n, y, gene, pos))
        r = analyze(m, n, y, gene, pos, species, dataset, sample, args.reps)
        rows.append(r)
        print(f"DONE {sample} n={r['N_Obs']} T={r['T_Obs']:.6g} "
              f"null={r['T_Null_Mean']:.6g} ratio={r['Ratio_Obs_over_Null']:.3f} "
              f"p={r['P_Empirical']:.4f} signal={r['Sample_Signal']}", flush=True)
    res = pd.DataFrame(rows)
    out = out_dir / "DS3_pretest_results.csv"
    res.to_csv(out, index=False)
    print(f"WROTE {out}", flush=True)

    by_species = {}
    for sp, sub in res.groupby("Species"):
        by_species[sp] = int(sub["Sample_Signal"].sum())
    n_strong_species = 0
    for sp, sub in res.groupby("Species"):
        if bool((sub.groupby("Dataset_ID")["Sample_Signal"].sum() >= 2).any()):
            n_strong_species += 1
    n_signal = int(res["Sample_Signal"].sum())
    if n_strong_species >= 2:
        verdict = "CONDITIONAL GO"
    elif n_signal >= 2:
        verdict = "CONDITIONAL"
    else:
        verdict = "STOP"
    print(f"PRETEST_SIGNAL_SAMPLES={n_signal} species_counts={by_species} "
          f"strong_species={n_strong_species}", flush=True)
    print(f"PRETEST_STAGE_DECISION={verdict} "
          "(diagnostic only; not a main analysis)", flush=True)


if __name__ == "__main__":
    main()
