#!/usr/bin/env python3
"""Evaluation of every model run on benchmark v1.2 (merged CSVs from postprocess_runs.py).

Error definitions (kcal/mol, model minus reference)
  err_raw       atomisation route with the model's own isolated-atom energies (no fitted parameter)
  err_cv        + five element-wise atom equivalents, 10-fold cross-validated with the SAME folds for every model (folds.csv)
  err_loo       same corrections, leave-one-out (analytic) - check on the fold choice
  err_sizefit   corrections fitted on molecules with <= 9 heavy atoms and applied to those with >= 10 (size extrapolation)
  err_cv_compiled   as err_cv, but against the compilation as it stands (median consensus, no ATcT replacement, no curation)
  err_cv_atct       as err_cv, against the compilation with the ATcT replacement only (no curation)
Statistics: u95 = 2 RMSD (primary), P95, RMSD, MAD, MSD, MedAD, MaxAD; percentile-bootstrap 95 % intervals (10 000 resamples of molecules);
paired comparisons with molecule-level and family-level (cluster) bootstrap; fold-to-fold spread of every statistic for every model.
"""
import sys; from pathlib import Path as _P; sys.path.insert(0, str(_P(__file__).resolve().parent))
import numpy as np, pandas as pd
from core import *
EVAL.mkdir(parents=True, exist_ok=True)

def loo_residuals(N, y):
    c = lstsq(N, y); r = y - N @ c; H = N @ np.linalg.pinv(N.T @ N) @ N.T
    return r / (1 - np.clip(np.diag(H), 0, 0.999999))

FAM = pd.read_csv(OUT / "families.csv").set_index("id").family
SINGLE = {"Pedley": "single value: Pedley", "Cox–Pilcher": "single value: Cox–Pilcher", "NIST WebBook": "single value: NIST WebBook", "Yaws handbook": "single value: Yaws handbook",
          "Cioslowski set": "single value: Cioslowski set", "additional literature": "single value: additional literature"}
def provenance(M):
    """disjoint provenance groups of the reference value"""
    g = np.where(M.tier == "A+", "ATcT TN 1.228 (tier A+)", np.where(M.curation_action == "replace", "replaced value (independent measurement)",
        np.where((M.n_values >= 2) & (M.tier == "A"), "several values, tier A", np.where(M.n_values >= 2, "several values, tier B or C", ""))))
    single = (g == ""); s = M.sources.where(single, "")
    return np.where(single, s.map(SINGLE).fillna("single value: other sources").where(single, ""), g)

def subsets(M):
    small = M.n_heavy <= 9; hc = (M.n_N == 0) & (M.n_O == 0) & (M.n_F == 0)
    S = {"all": np.ones(len(M), bool), "tier A+": M.tier == "A+", "tier A": M.tier == "A", "tier B": M.tier == "B", "tier C": M.tier == "C", "tiers A+ and A": M.tier.isin(["A+", "A"]),
         "<= 9 heavy atoms": small, ">= 10 heavy atoms": ~small, "tier A+, <= 9 heavy atoms": (M.tier == "A+") & small, "tier A, <= 9 heavy atoms": (M.tier == "A") & small,
         "tier A, >= 10 heavy atoms": (M.tier == "A") & ~small, "tier B, <= 9 heavy atoms": (M.tier == "B") & small, "tier B, >= 10 heavy atoms": (M.tier == "B") & ~small,
         "hydrocarbons": hc, "C, H, O only": (M.n_O > 0) & (M.n_N == 0) & (M.n_F == 0), "contains N": M.n_N > 0, "contains F": M.n_F > 0,
         "aromatic": M.n_arom_rings > 0, "two or more aromatic rings": M.n_arom_rings >= 2, "alicyclic": (M.n_rings > 0) & (M.n_arom_rings == 0), "acyclic": M.n_rings == 0,
         "no formal charges": M.charge_class == "neutral", "standard dipolar group": M.charge_class.str.startswith("standard"), "other charge-separated": M.charge_class.str.startswith("other"),
         "stereochemistry assigned": M.stereo_assumed, "stereochemistry given": ~M.stereo_assumed, "in SPICE v1": M.in_spice_v1_inputs, "not in SPICE v1": ~M.in_spice_v1_inputs,
         "in QM9": M.in_qm9, "not in QM9": ~M.in_qm9, "residual imaginary mode": M.n_imag > 0, "no imaginary mode": M.n_imag == 0,
         "rotatable bonds 0-1": M.n_rot <= 1, "rotatable bonds 2-4": (M.n_rot >= 2) & (M.n_rot <= 4), "rotatable bonds >= 5": M.n_rot >= 5}
    for lo, hi in [(1, 3), (4, 6), (7, 9), (10, 12), (13, 15), (16, 40)]: S[f"heavy atoms {lo}-{hi}"] = (M.n_heavy >= lo) & (M.n_heavy <= hi)
    for p in pd.unique(M.provenance): S[f"provenance: {p}"] = M.provenance == p
    return {k: np.asarray(v, bool) for k, v in S.items()}
CI_FOR = {"all", "tier A+", "tier A", "tier B", "tier C", "tiers A+ and A", "<= 9 heavy atoms", ">= 10 heavy atoms"}

rows, atomeq, foldrows, evaluated, screening = [], [], [], {}, {}
for m in MODELS:
    M0 = load_model(m)
    # ---- screening reference: the evaluation set BEFORE the individual examination of contradicted values (structure audit applied, compilation + ATcT values)
    scr = M0[M0.evaluate | M0.curation_category.fillna("").str.startswith("i:")].copy(); scr["ref_screen"] = np.where(scr.atct_id.notna(), scr.atct_dHf298_kcal, scr.dHf_compilation_kcal)
    screening[m] = pd.Series(cv_errors(scr, ref="ref_screen"), index=scr.id)
    # ---- reference variants (the fit never sees the molecule it predicts)
    Mc = M0[M0.evaluate_as_compiled].copy(); Mc["ref_atct"] = np.where(Mc.atct_id.notna(), Mc.atct_dHf298_kcal, Mc.dHf_compilation_kcal)
    e_comp = pd.Series(cv_errors(Mc, ref="dHf_compilation_kcal"), index=Mc.id); e_atct = pd.Series(cv_errors(Mc, ref="ref_atct"), index=Mc.id)
    M = M0[M0.evaluate].copy(); M["provenance"] = provenance(M); M["family"] = M.id.map(FAM)
    N = M[ELS].values.astype(float); y = (M.dHf_ref_kcal - M.dHf298_raw).values; f = folds(M.id.values)
    M["err_raw"] = M.dHf298_raw - M.dHf_ref_kcal; M["err_cv"] = cv_errors(M); M["pred_cv"] = M.dHf_ref_kcal + M.err_cv; M["err_loo"] = -loo_residuals(N, y)
    small = (M.n_heavy <= 9).values; c_small = lstsq(N[small], y[small]); M["err_sizefit"] = np.where(small, np.nan, M.dHf298_raw + N @ c_small - M.dHf_ref_kcal)
    M["err_cv_compiled"] = M.id.map(e_comp); M["err_cv_atct"] = M.id.map(e_atct); M["fold"] = f
    Ms = M.copy(); Ms["dHf298_raw"] = Ms.dHf298_raw_submitted; M["err_cv_zpve_twice"] = cv_errors(Ms)          # definition of the original submission, for the record
    c_all = lstsq(N, y); cf = np.array([lstsq(N[f != k], y[f != k]) for k in range(10)])
    atomeq.append(dict(model=m, **{e[2:]: c for e, c in zip(ELS, c_all)}, **{f"{e[2:]}_fold_sd": s for e, s in zip(ELS, cf.std(0, ddof=1))}, **{f"{e[2:]}_fit_small": c for e, c in zip(ELS, c_small)}))
    for k in range(10):
        d = metrics(M.err_cv[f == k].values); foldrows.append(dict(model=m, fold=k, n=d["n"], u95=d["u95"], RMSD=d["RMSD"], MAD=d["MAD"], MSD=d["MSD"]))
    M.to_csv(EVAL / f"{m}_evaluated.csv", index=False); evaluated[m] = M
    timing = dict(hours=M.seconds.sum() / 3600, median_s=M.seconds.median(), n_imag=int((M.n_imag > 0).sum()), n_floor=int((M.n_floor_modes > 0).sum()), n_failed=int((M0.failed & M0.evaluate).sum()) if "failed" in M0 else 0)
    def add(label, e, extra=None, ci=False, cl=None):
        e = np.asarray(e, float); e = e[np.isfinite(e)]
        if len(e) < 4: return
        d = dict(model=m, subset=label, **metrics(e))
        if ci:
            for st in ("u95", "MAD", "P95"): d[f"{st}_lo"], d[f"{st}_hi"] = boot_ci(e, st)
        d.update(extra or {}); rows.append(d)
    add("raw atomisation route (no fitted parameter)", M.err_raw, timing, ci=True)
    SUB = subsets(M)
    for lab in ("tier A+", "tier A", "tier B", "tier C", "tiers A+ and A", "<= 9 heavy atoms", ">= 10 heavy atoms"):
        add(f"raw atomisation route (no fitted parameter), {lab}", M.err_raw[SUB[lab]], ci=lab == "tier A+")
    add("protocol of the original submission (zero-point energy counted twice)", M.err_cv_zpve_twice)
    add("protocol of the original submission (zero-point energy counted twice), tier A+", M.err_cv_zpve_twice[SUB["tier A+"]])
    for lab, mask in SUB.items(): add(lab, M.err_cv[mask], timing if lab == "all" else None, ci=lab in CI_FOR)
    add("all, leave-one-out", M.err_loo); add(">= 10 heavy atoms, atom equivalents fitted on <= 9 heavy atoms", M.err_sizefit, ci=True)
    add("reference variant: compilation as it stands", e_comp.values, ci=True); add("reference variant: compilation + ATcT replacement", e_atct.values, ci=True)
    add("reference variant: curated (headline)", M.err_cv, ci=True)
    common = M.id[M.id.isin(e_comp.index)]; add("curated set, molecules common with the as-compiled set", M.set_index("id").err_cv.reindex(common))
    rows[-1]["slope_err_per_heavy_atom"] = float(np.polyfit(M.n_heavy, M.err_cv, 1)[0])
S = pd.DataFrame(rows); S.to_csv(EVAL / "summary_long.csv", index=False)
pd.DataFrame(atomeq).to_csv(EVAL / "atom_equivalents.csv", index=False)
FR = pd.DataFrame(foldrows); FR.to_csv(EVAL / "fold_metrics.csv", index=False)
FS = FR.groupby("model").agg(MAD_mean=("MAD", "mean"), MAD_sd=("MAD", lambda s: s.std(ddof=1)), MAD_min=("MAD", "min"), MAD_max=("MAD", "max"),
                             RMSD_mean=("RMSD", "mean"), RMSD_sd=("RMSD", lambda s: s.std(ddof=1)), RMSD_min=("RMSD", "min"), RMSD_max=("RMSD", "max")).reindex(MODELS)
FS.to_csv(EVAL / "fold_stability.csv")

# ------------------------------------------------------------------ headline table
g = lambda sub, col: [S[(S.model == m) & (S.subset == sub)][col].iloc[0] if len(S[(S.model == m) & (S.subset == sub)]) else np.nan for m in MODELS]
H = pd.DataFrame({"model": [LABEL[m] for m in MODELS], "n": g("all", "n"), "u95": g("all", "u95"), "u95_lo": g("all", "u95_lo"), "u95_hi": g("all", "u95_hi"), "P95": g("all", "P95"),
                  "RMSD": g("all", "RMSD"), "MAD": g("all", "MAD"), "MAD_lo": g("all", "MAD_lo"), "MAD_hi": g("all", "MAD_hi"), "MSD": g("all", "MSD"), "MedAD": g("all", "MedAD"), "MaxAD": g("all", "MaxAD"),
                  "within1": g("all", "within1"), "within2": g("all", "within2"), "LOO_MAD": g("all, leave-one-out", "MAD"),
                  "n_Aplus": g("tier A+", "n"), "u95_Aplus": g("tier A+", "u95"), "u95_Aplus_lo": g("tier A+", "u95_lo"), "u95_Aplus_hi": g("tier A+", "u95_hi"), "P95_Aplus": g("tier A+", "P95"),
                  "MAD_Aplus": g("tier A+", "MAD"), "MSD_Aplus": g("tier A+", "MSD"), "u95_AplusA": g("tiers A+ and A", "u95"), "MAD_AplusA": g("tiers A+ and A", "MAD"),
                  "u95_size_extrap": g(">= 10 heavy atoms, atom equivalents fitted on <= 9 heavy atoms", "u95"), "MAD_size_extrap": g(">= 10 heavy atoms, atom equivalents fitted on <= 9 heavy atoms", "MAD"),
                  "raw_u95": g("raw atomisation route (no fitted parameter)", "u95"), "raw_u95_lo": g("raw atomisation route (no fitted parameter)", "u95_lo"),
                  "raw_u95_hi": g("raw atomisation route (no fitted parameter)", "u95_hi"), "raw_P95": g("raw atomisation route (no fitted parameter)", "P95"),
                  "raw_MAD": g("raw atomisation route (no fitted parameter)", "MAD"), "raw_MSD": g("raw atomisation route (no fitted parameter)", "MSD"),
                  "raw_u95_Aplus": g("raw atomisation route (no fitted parameter), tier A+", "u95"), "raw_u95_Aplus_lo": g("raw atomisation route (no fitted parameter), tier A+", "u95_lo"),
                  "raw_u95_Aplus_hi": g("raw atomisation route (no fitted parameter), tier A+", "u95_hi"), "raw_P95_Aplus": g("raw atomisation route (no fitted parameter), tier A+", "P95"),
                  "raw_MAD_Aplus": g("raw atomisation route (no fitted parameter), tier A+", "MAD"), "raw_MSD_Aplus": g("raw atomisation route (no fitted parameter), tier A+", "MSD"),
                  "submitted_u95": g("protocol of the original submission (zero-point energy counted twice)", "u95"), "submitted_MAD": g("protocol of the original submission (zero-point energy counted twice)", "MAD"),
                  "submitted_u95_Aplus": g("protocol of the original submission (zero-point energy counted twice), tier A+", "u95"),
                  "submitted_MAD_Aplus": g("protocol of the original submission (zero-point energy counted twice), tier A+", "MAD"),
                  "n_imag": g("all", "n_imag"), "GPU_h": g("all", "hours"), "median_s_per_molecule": g("all", "median_s")})
H.to_csv(EVAL / "headline.csv", index=False)
pd.set_option("display.width", 260); pd.set_option("display.float_format", "{:.2f}".format)
print(H[["model", "n", "u95", "u95_lo", "u95_hi", "P95", "RMSD", "MAD", "MSD", "MedAD", "n_Aplus", "u95_Aplus", "u95_Aplus_lo", "u95_Aplus_hi", "P95_Aplus", "MAD_Aplus", "MSD_Aplus", "GPU_h"]].to_string(index=False))
print("\nraw atomisation route (no fitted parameter) and the protocol of the original submission:")
print(H[["model", "raw_u95", "raw_P95", "raw_MAD", "raw_MSD", "raw_u95_Aplus", "raw_P95_Aplus", "raw_MAD_Aplus", "raw_MSD_Aplus", "submitted_u95", "submitted_MAD", "submitted_u95_Aplus", "submitted_MAD_Aplus"]].to_string(index=False))
print("\nfold-to-fold spread (ten folds):"); print(FS.round(2).to_string())

# ------------------------------------------------------------------ paired comparisons: molecule-level and family-level bootstrap
E = pd.concat([evaluated[m].set_index("id").err_cv.rename(m) for m in MODELS], axis=1); E.to_csv(EVAL / "errors_cv_wide.csv")
pd.concat([screening[m].rename(m) for m in MODELS], axis=1).to_csv(EVAL / "errors_cv_wide_screening.csv")
pd.concat([evaluated[m].set_index("id").err_raw.rename(m) for m in MODELS], axis=1).to_csv(EVAL / "errors_raw_wide.csv")
pairs = []
for i, a in enumerate(MODELS):
    for b in MODELS[i + 1:]:
        d = E[[a, b]].dropna(); ea, eb = d[a].values, d[b].values; fam = FAM.reindex(d.index).values
        dm, lo, hi = boot_diff(ea, eb, "MAD"); _, flo, fhi = boot_diff(ea, eb, "MAD", clusters=fam, nboot=4000)
        du, ulo, uhi = boot_diff(ea, eb, "u95"); _, uflo, ufhi = boot_diff(ea, eb, "u95", clusters=fam, nboot=4000)
        pairs.append(dict(model_a=a, model_b=b, n=len(d), MAD_a=np.abs(ea).mean(), MAD_b=np.abs(eb).mean(), dMAD=dm, dMAD_lo=lo, dMAD_hi=hi, dMAD_family_lo=flo, dMAD_family_hi=fhi,
                          dMAD_excludes_zero=bool(lo > 0 or hi < 0), dMAD_family_excludes_zero=bool(flo > 0 or fhi < 0), u95_a=STAT["u95"](ea), u95_b=STAT["u95"](eb), du95=du, du95_lo=ulo, du95_hi=uhi,
                          du95_family_lo=uflo, du95_family_hi=ufhi, du95_excludes_zero=bool(ulo > 0 or uhi < 0), pearson_r=np.corrcoef(ea, eb)[0, 1], spearman_r=d[a].corr(d[b], method="spearman"),
                          covariance=np.cov(ea, eb)[0, 1]))
P = pd.DataFrame(pairs); P.to_csv(EVAL / "paired_comparisons.csv", index=False)
print("\npaired comparisons with UMA-m (difference of MAD; molecule-level and family-level 95 % intervals):")
print(P[P.model_a == "uma-m"][["model_b", "n", "dMAD", "dMAD_lo", "dMAD_hi", "dMAD_family_lo", "dMAD_family_hi", "du95", "du95_lo", "du95_hi", "du95_family_lo", "du95_family_hi"]].to_string(index=False))
print("families:", FAM.reindex(E.index).nunique())
