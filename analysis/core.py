#!/usr/bin/env python3
"""Shared definitions of the analysis layer (benchmark v1.2).

Errors are model minus reference, in kcal/mol.  The only fitted quantities are five element-wise atom equivalents (H, C, N, O, F) that absorb the
model's isolated-atom reference energies; they are always estimated out of sample (10-fold cross-validation with the fold file folds.csv, the same
folds for every model).

Accuracy measures (thermochemical convention, Ruscic, Int. J. Quantum Chem. 2014, 114, 1097):
    u95    = 2 x RMSD            the 95 % uncertainty estimate (primary measure)
    P95    = 95th percentile of the absolute errors (distribution-free companion of u95; equal to u95 for unbiased normal errors)
    RMSD, MAD (mean absolute deviation), MSD (mean signed deviation), MedAD, maximum absolute deviation
"""
import json, hashlib
import numpy as np, pandas as pd
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
OUT = Path(__file__).resolve().parent / "output"; EVAL = OUT / "eval"
MODELS = ["uma-m", "uma-s", "aimnet2", "mace-off23-medium", "egret-1", "mace-off23-small", "ani-1ccx", "egret-1e", "ani-2x", "xtb-gfn2"]
LABEL = {"uma-m": "UMA-m 1.1", "uma-s": "UMA-s 1.1", "mace-off23-medium": "MACE-OFF23 medium", "mace-off23-small": "MACE-OFF23 small", "aimnet2": "AIMNet2",
         "ani-2x": "ANI-2x", "ani-1ccx": "ANI-1ccx", "xtb-gfn2": "GFN2-xTB", "egret-1": "Egret-1", "egret-1e": "Egret-1e"}
ELS = ["n_H", "n_C", "n_N", "n_O", "n_F"]
NBOOT = 10000

def benchmark():
    return pd.read_csv(ROOT / "hf298_benchmark.csv")

def folds(ids):
    """fold of every molecule: the assignment of the original submission (permutation with seed 2026 of the v1.1 evaluation set) is kept;
    molecules that entered the evaluation set later get a fold from a hash of their id.  Stored in folds.csv."""
    f = pd.read_csv(ROOT / "folds.csv").set_index("id").fold
    return f.reindex(ids).values.astype(int)

def make_fold_file():
    old = pd.read_csv(ROOT / "build" / "evaluation_ids_v1.1.csv").id.values                      # ids of the v1.1 evaluation set, in file order
    perm = np.random.default_rng(2026).permutation(len(old)); fold = np.empty(len(old), int)
    for k, te in enumerate(np.array_split(perm, 10)): fold[te] = k
    F = dict(zip(old, fold))
    for i in benchmark().id:
        if i not in F: F[i] = int(hashlib.sha256(i.encode()).hexdigest(), 16) % 10
    pd.DataFrame({"id": list(F), "fold": list(F.values())}).sort_values("id").to_csv(ROOT / "folds.csv", index=False)

def metrics(e):
    e = np.asarray(e, float); e = e[np.isfinite(e)]; a = np.abs(e)
    if len(e) == 0: return dict(n=0)
    rmsd = float(np.sqrt((e ** 2).mean()))
    return dict(n=int(len(e)), u95=2 * rmsd, P95=float(np.percentile(a, 95)), RMSD=rmsd, MAD=float(a.mean()), MSD=float(e.mean()), MedAD=float(np.median(a)), MaxAD=float(a.max()),
                within1=float(100 * np.mean(a <= 1)), within2=float(100 * np.mean(a <= 2)))

STAT = {"u95": lambda x, axis=None: 2 * np.sqrt((x ** 2).mean(axis=axis)), "RMSD": lambda x, axis=None: np.sqrt((x ** 2).mean(axis=axis)),
        "MAD": lambda x, axis=None: np.abs(x).mean(axis=axis), "MSD": lambda x, axis=None: x.mean(axis=axis),
        "P95": lambda x, axis=None: np.percentile(np.abs(x), 95, axis=axis), "MedAD": lambda x, axis=None: np.median(np.abs(x), axis=axis)}

def _resample(n, clusters, rng, nboot):
    """index arrays of bootstrap resamples: molecules, or whole clusters (families) when clusters is given"""
    if clusters is None:
        for _ in range(0, nboot, 500): yield rng.integers(0, n, (min(500, nboot), n))
    else:
        groups = list(pd.Series(np.arange(n)).groupby(np.asarray(clusters)).apply(lambda s: s.values).values)
        for _ in range(nboot): yield [np.concatenate([groups[j] for j in rng.integers(0, len(groups), len(groups))])]

def boot_ci(e, stat="u95", clusters=None, seed=0, nboot=NBOOT):
    """95 % percentile bootstrap interval of a statistic of the errors"""
    e = np.asarray(e, float); f = STAT[stat]; rng = np.random.default_rng(seed); vals = []
    for idx in _resample(len(e), clusters, rng, nboot):
        vals.extend(f(e[idx], axis=1) if clusters is None else [f(e[idx[0]])])
    return float(np.percentile(vals, 2.5)), float(np.percentile(vals, 97.5))

def boot_diff(ea, eb, stat="MAD", clusters=None, seed=0, nboot=NBOOT):
    """paired bootstrap of stat(model a) - stat(model b) on the same molecules: value, 95 % interval"""
    ea, eb = np.asarray(ea, float), np.asarray(eb, float); f = STAT[stat]; rng = np.random.default_rng(seed); vals = []
    for idx in _resample(len(ea), clusters, rng, nboot):
        vals.extend(f(ea[idx], axis=1) - f(eb[idx], axis=1) if clusters is None else [f(ea[idx[0]]) - f(eb[idx[0]])])
    return float(f(ea) - f(eb)), float(np.percentile(vals, 2.5)), float(np.percentile(vals, 97.5))

def lstsq(N, y): return np.linalg.lstsq(N, y, rcond=None)[0]

def huber_fit(N, y, delta=2.0, iters=50):
    """iteratively reweighted least squares for the Huber loss (threshold delta, kcal/mol)"""
    c = lstsq(N, y)
    for _ in range(iters):
        r = y - N @ c; w = np.where(np.abs(r) <= delta, 1.0, delta / np.maximum(np.abs(r), 1e-12)); sw = np.sqrt(w)
        c_new = lstsq(N * sw[:, None], y * sw)
        if np.allclose(c, c_new, atol=1e-10): break
        c = c_new
    return c

def cv_errors(M, ref="dHf_ref_kcal", fit_mask=None, fit=lstsq):
    """out-of-sample errors of the atom-equivalent route.  M: per-molecule table of one model (columns dHf298_raw, element counts, id).
    fit_mask: molecules that may be used for fitting (default all); a molecule is never used to fit its own prediction."""
    N = M[ELS].values.astype(float); y = (M[ref] - M.dHf298_raw).values; f = folds(M.id.values)
    fm = np.ones(len(M), bool) if fit_mask is None else np.asarray(fit_mask, bool); corr = np.zeros(len(M))
    for k in range(10):
        te = f == k; tr = (~te) & fm & np.isfinite(y)
        corr[te] = N[te] @ fit(N[tr], y[tr])
    return M.dHf298_raw.values + corr - M[ref].values

def load_model(m, B=None):
    """merged per-molecule table of one model restricted to molecules the model supports and that did not fail catastrophically"""
    M = pd.read_csv(OUT / f"{m}_merged.csv")
    return M[M.supported & M.dHf298_raw.notna() & ~M.failed].copy()

def raw_records(m):
    d = {}
    with open(ROOT / "raw_results" / f"{m}.jsonl") as f:
        for l in f:
            r = json.loads(l); d[r["id"]] = r
    return d
