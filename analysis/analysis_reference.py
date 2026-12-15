#!/usr/bin/env python3
"""Tests of the reference-error explanation (benchmark v1.2).

1. ATcT versus compilation for the molecules matched by structure:  D_i = dHf(ATcT)_i - dHf(compilation)_i = sum_e n_ie d_e + eps_i.
   Element offsets d_e (bootstrap intervals), held-out residuals eps_i (10-fold), by kind of compilation source, and the effect on the model
   errors of shifting every non-ATcT reference by the fitted offsets.
2. Robustness of the five atom equivalents: fit on all tiers (as submitted), on tiers A+ and A only, on tier A+ only, and with a Huber loss.
   Tier statistics and stability of the list of contradicted reference values under each fit.
3. Shared and model-specific error by tier: covariance of the errors of different models, variance of the across-model mean error against the
   mean within-molecule variance, on all molecules and on subsets matched to tier A+ in size and elemental composition.
"""
import sys; from pathlib import Path as _P; sys.path.insert(0, str(_P(__file__).resolve().parent))
from functools import partial
import numpy as np, pandas as pd
from core import *
pd.set_option("display.width", 250); pd.set_option("display.float_format", "{:.2f}".format)
B = benchmark().set_index("id"); KJ = 1 / 4.184; rng = np.random.default_rng(7)
ev = {m: pd.read_csv(EVAL / f"{m}_evaluated.csv").set_index("id") for m in MODELS}
E = pd.read_csv(EVAL / "errors_cv_wide.csv", index_col=0)
FAMILY = ["uma-m", "aimnet2", "mace-off23-medium"]            # the three wB97M-trained lineages (UMA / AIMNet2 / MACE-OFF23); Egret-1 shares MACE-OFF23's
THR = 3.0

# ====================================================================== 1. ATcT minus compilation
A = B[B.atct_id.notna() & (B.tier_compilation != "X") & ~B.exclude_reason.fillna("").str.startswith("elemental")].copy()
def median_without_atct(s):
    v = [float(x.split("=")[1]) for x in s.split(";") if not x.startswith("ATcT=")]
    return np.median(v) if v else np.nan
A["comp_noATcT_kcal"] = A.bains_values_kJ.map(median_without_atct) * KJ
src_kind = lambda s: ("evaluated compilations (Pedley, Cox–Pilcher, JANAF, JPL)" if any(k in s for k in ["Pedley", "Cox–Pilcher", "JANAF", "JPL"]) else
                      "NIST WebBook without an evaluated compilation" if "NIST" in s else "secondary sets, Yaws or the compilation's ATcT column only")
A["source_kind"] = A.sources.map(src_kind)
rows1, offs = [], []
for label, col in [("compilation median (all columns)", "dHf_compilation_kcal"), ("compilation median without its own ATcT column", "comp_noATcT_kcal")]:
    D = A[A[col].notna()].copy(); D["delta"] = D.atct_dHf298_kcal - D[col]
    N = D[ELS].values.astype(float); y = D.delta.values; f = folds(D.index.values); c = lstsq(N, y)
    bs = np.array([lstsq(N[i], y[i]) for i in rng.integers(0, len(D), (2000, len(D)))])
    offs.append(dict(reference=label, n=len(D), **{e[2:]: v for e, v in zip(ELS, c)}, **{f"{e[2:]}_lo": v for e, v in zip(ELS, np.percentile(bs, 2.5, axis=0))},
                     **{f"{e[2:]}_hi": v for e, v in zip(ELS, np.percentile(bs, 97.5, axis=0))}))
    eps = np.zeros(len(D))
    for k in range(10):
        te = f == k; eps[te] = y[te] - N[te] @ lstsq(N[~te], y[~te])
    D["eps"] = eps
    for sub, mask in [("all matched molecules", np.ones(len(D), bool))] + [(k, (D.source_kind == k).values) for k in sorted(D.source_kind.unique())]:
        d, e_ = D.delta[mask].values, D.eps[mask].values
        rows1.append(dict(reference=label, subset=sub, n=int(mask.sum()), mean_delta=d.mean(), RMS_delta=np.sqrt((d ** 2).mean()), RMS_heldout_residual=np.sqrt((e_ ** 2).mean()),
                          MAD_residual=np.abs(e_).mean(), P95_residual=np.percentile(np.abs(e_), 95), n_gt1=int((np.abs(e_) > 1).sum()), n_gt2=int((np.abs(e_) > 2).sum()), max_abs=np.abs(e_).max()))
    if col == "dHf_compilation_kcal":
        D[["name", "sources", "n_values", "dHf_compilation_kcal", "atct_dHf298_kcal", "atct_unc_kcal", "delta", "eps", "source_kind"]].sort_values("eps", key=np.abs, ascending=False).to_csv(EVAL / "atct_minus_compilation_per_molecule.csv")
        c_main = c
OFF = pd.DataFrame(offs); OFF.to_csv(EVAL / "atct_minus_compilation_element_offsets.csv", index=False)
R1 = pd.DataFrame(rows1); R1.to_csv(EVAL / "atct_minus_compilation_residuals.csv", index=False)
print("=== 1. ATcT TN 1.228 minus compilation: element offsets (kcal/mol per atom, 95 % bootstrap interval)"); print(OFF.round(3).to_string(index=False))
print(R1.to_string(index=False))
# effect on the models: shift every non-ATcT reference by the fitted element offsets and re-evaluate out of sample
rows = []
for m in ["uma-m", "aimnet2", "mace-off23-medium", "ani-1ccx"]:
    M = ev[m].reset_index(); shift = np.where(M.tier == "A+", 0.0, M[ELS].values.astype(float) @ c_main); M["ref_shift"] = M.dHf_ref_kcal + shift
    e0, e1 = M.err_cv.values, cv_errors(M, ref="ref_shift")
    for sub, mask in [("all", np.ones(len(M), bool)), ("tier A+", (M.tier == "A+").values), ("tiers A, B, C", (M.tier != "A+").values)]:
        rows.append(dict(model=LABEL[m], subset=sub, n=int(mask.sum()), u95=STAT["u95"](e0[mask]), u95_shifted=STAT["u95"](e1[mask]), MAD=STAT["MAD"](e0[mask]), MAD_shifted=STAT["MAD"](e1[mask]),
                         MSD=e0[mask].mean(), MSD_shifted=e1[mask].mean(), RMS_change_of_error=np.sqrt(((e1 - e0)[mask] ** 2).mean())))
SH = pd.DataFrame(rows); SH.to_csv(EVAL / "atct_offset_shift_effect_on_models.csv", index=False)
print("\nmodel errors when every non-ATcT reference is shifted by the element offsets (mean shift %.2f kcal/mol):" % np.mean(np.abs(B[B.evaluate & (B.tier != "A+")][ELS].values.astype(float) @ c_main)))
print(SH.to_string(index=False))

# ====================================================================== 2. atom-equivalent robustness and stability of the contradiction list
def contradicted(Ew, thr=THR):
    fam = Ew[FAMILY].median(axis=1); F = pd.concat([fam.rename("fam"), Ew["ani-1ccx"], Ew["ani-2x"]], axis=1); avail = F.notna().sum(axis=1)
    ok = (((F > thr).sum(axis=1) == avail) | ((F < -thr).sum(axis=1) == avail)) & (avail >= 2) & fam.notna()
    return set(F.index[ok]), fam
variants = {"least squares, all tiers (as submitted)": {}, "least squares, tiers A+ and A": dict(fit_tiers=["A+", "A"]), "least squares, tier A+": dict(fit_tiers=["A+"]),
            "Huber loss (2 kcal/mol), all tiers": dict(fit=partial(huber_fit, delta=2.0))}
EV, rows, coefs = {}, [], []
for vname, kw in variants.items():
    Ew = {}
    for m in MODELS:
        M = ev[m].reset_index(); fm = M.tier.isin(kw["fit_tiers"]).values if "fit_tiers" in kw else None; fit = kw.get("fit", lstsq)
        e = cv_errors(M, fit_mask=fm, fit=fit); Ew[m] = pd.Series(e, index=M.id)
        N = M[ELS].values.astype(float); y = (M.dHf_ref_kcal - M.dHf298_raw).values; sel = fm if fm is not None else np.ones(len(M), bool)
        coefs.append(dict(fit=vname, model=LABEL[m], n_fit=int(sel.sum()), **dict(zip("HCNOF", fit(N[sel], y[sel])))))
        for sub, mask in [("all", np.ones(len(M), bool)), ("tier A+", (M.tier == "A+").values), ("tier A", (M.tier == "A").values), ("tier B", (M.tier == "B").values)]:
            d = metrics(e[mask]); rows.append(dict(fit=vname, model=LABEL[m], subset=sub, n=d["n"], u95=d["u95"], P95=d["P95"], MAD=d["MAD"], MSD=d["MSD"]))
    EV[vname] = pd.DataFrame(Ew)
AR = pd.DataFrame(rows); AR.to_csv(EVAL / "atom_equivalent_fit_variants_metrics.csv", index=False); pd.DataFrame(coefs).to_csv(EVAL / "atom_equivalent_fit_variants_coefficients.csv", index=False)
print("\n=== 2. atom-equivalent fit variants: UMA-m"); print(AR[AR.model == "UMA-m 1.1"].pivot(index="fit", columns="subset", values=["u95", "MAD", "MSD"]).reindex(list(variants)).to_string())
print(pd.DataFrame(coefs)[lambda d: d.model == "UMA-m 1.1"].round(2).to_string(index=False))
base, fam0 = contradicted(EV[list(variants)[0]]); crow = []; member = pd.DataFrame(index=sorted(set().union(*[contradicted(EV[v])[0] for v in variants])))
for vname in variants:
    c, fam = contradicted(EV[vname]); member[vname] = member.index.isin(c); common = sorted(base & c)
    crow.append(dict(fit=vname, n=len(c), common_with_submitted=len(common), only_this_fit=len(c - base), not_in_this_fit=len(base - c),
                     sign_changes=int((np.sign(fam0.reindex(common)) != np.sign(fam.reindex(common))).sum()), **{f"tier {t}": int((B.loc[sorted(c), "tier"] == t).sum()) for t in ["A+", "A", "B", "C"]}))
CS = pd.DataFrame(crow); CS.to_csv(EVAL / "contradiction_list_stability.csv", index=False); print("\nstability of the list of contradicted reference values:"); print(CS.to_string(index=False))
member["n_fits"] = member[list(variants)].sum(axis=1); member["family_median_dev"] = fam0.reindex(member.index); member["abs_dev"] = member.family_median_dev.abs()
for lo, hi in [(3, 4), (4, 5), (5, 8), (8, 100)]:
    s = member[(member.abs_dev >= lo) & (member.abs_dev < hi) & member[list(variants)[0]]]
    print(f"   submitted-rule entries with |ωB97M-family deviation| in [{lo}, {hi}): {len(s):3d}, flagged under all four fits: {int((s.n_fits == 4).sum())}")
core_set = member[member.n_fits == 4]; print("   flagged under all four fits:", len(core_set), "| under at least one:", len(member))
member.join(B[["name", "tier", "n_values", "sources"]]).to_csv(EVAL / "contradiction_membership_by_fit.csv")

# ====================================================================== 3. shared and model-specific error by tier
def decompose(X):
    """X: molecules x models errors (complete rows).  Returns SD of the across-model mean error (shared), root mean within-molecule variance (model-specific), mean covariance."""
    mean_i = X.mean(axis=1); C = np.cov(X.T); off = C[np.triu_indices_from(C, k=1)]
    return dict(n=len(X), sd_total=np.sqrt(np.mean(np.var(X, axis=0, ddof=1))), sd_shared=mean_i.std(ddof=1), rms_shared=np.sqrt((mean_i ** 2).mean()),
                sd_specific=np.sqrt(np.mean(X.var(axis=1, ddof=1))), mean_covariance=off.mean(), mean_pearson=np.mean(np.corrcoef(X.T)[np.triu_indices(X.shape[1], k=1)]))
def strata(T): return (np.minimum(T.n_heavy, 12).clip(lower=1).map(lambda n: "1-3" if n <= 3 else "4-6" if n <= 6 else "7-9" if n <= 9 else "10+") + "|" +
                       np.where(T.n_F > 0, "F", np.where(T.n_N > 0, "N", np.where(T.n_O > 0, "O", "HC"))))
sets = {"ωB97M-trained lineages (UMA-m, AIMNet2, MACE-OFF23 medium)": FAMILY, "the same three and ANI-1ccx (fluorine-free molecules)": FAMILY + ["ani-1ccx"]}
rows3 = []
for sname, mods in sets.items():
    X = E[mods].dropna(); T = B.loc[X.index]; st = strata(T); ref = st[T.tier == "A+"].value_counts()
    for tier in ["A+", "A", "B", "C"]:
        ids = X.index[(T.tier == tier).values]
        if len(ids) < 8: continue
        d = decompose(X.loc[ids].values); bs = []
        for _ in range(2000):
            j = rng.integers(0, len(ids), len(ids)); dd = decompose(X.loc[ids].values[j]); bs.append((dd["sd_shared"], dd["sd_specific"], dd["mean_covariance"]))
        bs = np.array(bs); d.update(models=sname, tier=tier, matching="none", sd_shared_lo=np.percentile(bs[:, 0], 2.5), sd_shared_hi=np.percentile(bs[:, 0], 97.5),
                                    sd_specific_lo=np.percentile(bs[:, 1], 2.5), sd_specific_hi=np.percentile(bs[:, 1], 97.5), cov_lo=np.percentile(bs[:, 2], 2.5), cov_hi=np.percentile(bs[:, 2], 97.5))
        rows3.append(d)
        if tier == "A+": continue
        # matched to tier A+ in size and elemental composition: resample this tier with the stratum frequencies of tier A+ (strata present in both)
        stt = st.loc[ids]; common = [s for s in ref.index if (stt == s).sum() >= 3]; w = ref[common] / ref[common].sum(); acc = []
        pools = {s: np.where((stt == s).values)[0] for s in common}; Xt = X.loc[ids].values; nm = int(min(len(ids), 400))
        for _ in range(2000):
            cnt = rng.multinomial(nm, w.values); j = np.concatenate([rng.choice(pools[s], c, replace=True) for s, c in zip(common, cnt) if c > 0]); dd = decompose(Xt[j]); acc.append((dd["sd_shared"], dd["sd_specific"], dd["mean_covariance"], dd["mean_pearson"], dd["rms_shared"]))
        acc = np.array(acc); rows3.append(dict(models=sname, tier=tier, matching="size and composition matched to tier A+", n=len(ids), sd_shared=acc[:, 0].mean(), sd_shared_lo=np.percentile(acc[:, 0], 2.5),
                          sd_shared_hi=np.percentile(acc[:, 0], 97.5), sd_specific=acc[:, 1].mean(), sd_specific_lo=np.percentile(acc[:, 1], 2.5), sd_specific_hi=np.percentile(acc[:, 1], 97.5),
                          mean_covariance=acc[:, 2].mean(), cov_lo=np.percentile(acc[:, 2], 2.5), cov_hi=np.percentile(acc[:, 2], 97.5), mean_pearson=acc[:, 3].mean(), rms_shared=acc[:, 4].mean(),
                          strata_used=len(common), share_of_Aplus_strata=float(ref[common].sum() / ref.sum())))
    # the same on the matched A+ strata for A+ itself is the unmatched A+ row
SD = pd.DataFrame(rows3); SD.to_csv(EVAL / "shared_error_by_tier.csv", index=False)
print("\n=== 3. shared (across-model mean) and model-specific error by tier, kcal/mol")
print(SD[["models", "tier", "matching", "n", "sd_shared", "sd_shared_lo", "sd_shared_hi", "sd_specific", "sd_specific_lo", "sd_specific_hi", "mean_covariance", "mean_pearson"]].to_string(index=False))
# ATcT uncertainties of the A+ references (95 %): size of the benchmark term in u95(measured)^2 = u95(true)^2 + u95(bench)^2
ua = B[B.evaluate & (B.tier == "A+")].atct_unc_kcal
print("\nATcT 95 %% uncertainties of the %d tier-A+ references: RMS %.3f, median %.3f, max %.2f kcal/mol" % (len(ua), np.sqrt((ua ** 2).mean()), ua.median(), ua.max()))
pd.DataFrame([dict(n=len(ua), rms_u95=np.sqrt((ua ** 2).mean()), median_u95=ua.median(), max_u95=ua.max())]).to_csv(EVAL / "atct_uncertainty_of_tier_Aplus.csv", index=False)
