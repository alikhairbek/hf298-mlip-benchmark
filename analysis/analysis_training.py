#!/usr/bin/env python3
"""Training-set membership / structural familiarity (benchmark v1.2).

A molecule is a 'member' when its connectivity occurs among the SPICE 1.x input molecules or in QM9.  Membership is a property of the molecule,
not of a model: OMol25 (UMA) contains recomputed SPICE2, ANI-2x and GEOM subsets, MACE-OFF23 and Egret-1 were trained on SPICE-derived data,
ANI-2x and ANI-1ccx descend from ANI-1x (GDB-derived, up to 8 heavy atoms).  None of the potentials is therefore a membership-free control.
GFN2-xTB is not a trained potential and serves as the control for everything that distinguishes member from non-member molecules other than
training exposure (size, composition, quality of the reference value).

For every model: |error| inside minus outside, (a) unadjusted, (b) restricted to <= 9 heavy atoms and tiers A+/A, (c) stratified by
size bin x composition class x tier group (strata that contain both kinds of molecule; weights = stratum size), and the same contrast
relative to GFN2-xTB after dividing by each model's overall MAD (a relative difference-in-differences).
"""
import sys; from pathlib import Path as _P; sys.path.insert(0, str(_P(__file__).resolve().parent))
import numpy as np, pandas as pd
from core import *
pd.set_option("display.width", 260); pd.set_option("display.float_format", "{:.2f}".format)
B = benchmark().set_index("id"); E = pd.read_csv(EVAL / "errors_cv_wide.csv", index_col=0)
comp = np.where((B.n_N == 0) & (B.n_O == 0) & (B.n_F == 0), "CH", np.where(B.n_F > 0, "F", np.where(B.n_N > 0, "N", "CHO")))
size = pd.cut(B.n_heavy, [0, 4, 6, 9, 12, 100], labels=["1-4", "5-6", "7-9", "10-12", "13+"]).astype(str)
tg = np.where(B.tier == "A+", "A+", np.where(B.tier == "A", "A", "B/C"))
B["stratum_m"] = pd.Series(comp, index=B.index) + "|" + size + "|" + pd.Series(tg, index=B.index)
print("membership counts in the evaluation set:", {k: int(B.loc[B.evaluate, k].sum()) for k in ("in_spice_v1_inputs", "in_qm9")}, "| both:", int((B.evaluate & B.in_spice_v1_inputs & B.in_qm9).sum()), "| of", int(B.evaluate.sum()))
print(pd.crosstab(B.loc[B.evaluate, "tier"], [B.loc[B.evaluate, "in_spice_v1_inputs"], B.loc[B.evaluate, "in_qm9"]]).to_string())
print("heavy atoms, median: SPICE members", B[B.evaluate & B.in_spice_v1_inputs].n_heavy.median(), "non-members", B[B.evaluate & ~B.in_spice_v1_inputs].n_heavy.median(),
      "| QM9 members", B[B.evaluate & B.in_qm9].n_heavy.median(), "non-members", B[B.evaluate & ~B.in_qm9].n_heavy.median())
rng = np.random.default_rng(11)
def contrast(a, member, strata=None, nboot=4000):
    """mean |error| of members minus non-members; stratified if strata is given (only strata with both kinds; weights = stratum size)"""
    def est(a, member, strata):
        if strata is None: return a[member].mean() - a[~member].mean(), int(member.sum()), int((~member).sum())
        df = pd.DataFrame({"a": a, "m": member, "s": strata}); g = df.groupby(["s", "m"]).a.agg(["mean", "size"]).unstack("m")
        g = g.dropna()
        if len(g) == 0: return np.nan, 0, 0
        w = g["size"].sum(axis=1); d = g["mean"][True] - g["mean"][False]
        return float((w * d).sum() / w.sum()), int(g["size"][True].sum()), int(g["size"][False].sum())
    v, n1, n0 = est(a, member, strata); bs = []
    for _ in range(nboot):
        j = rng.integers(0, len(a), len(a)); bs.append(est(a[j], member[j], None if strata is None else strata[j])[0])
    return v, float(np.nanpercentile(bs, 2.5)), float(np.nanpercentile(bs, 97.5)), n1, n0
rows = []
for flag, fl in [("in_spice_v1_inputs", "SPICE 1.x inputs"), ("in_qm9", "QM9")]:
    for m in MODELS:
        e = E[m].dropna(); ids = e.index; a = e.abs().values; mem = B.loc[ids, flag].values.astype(bool); st = B.loc[ids, "stratum_m"].values
        sm = ((B.loc[ids, "n_heavy"] <= 9) & B.loc[ids, "tier"].isin(["A+", "A"])).values
        for lab, (v, lo, hi, n1, n0) in [("unadjusted", contrast(a, mem, nboot=2000)), ("<= 9 heavy atoms, tiers A+ and A", contrast(a[sm], mem[sm], nboot=2000)),
                                         ("stratified by size, composition and tier", contrast(a, mem, st, nboot=1000))]:
            rows.append(dict(membership=fl, model=m, comparison=lab, n_members=n1, n_nonmembers=n0, MAD_members_minus_nonmembers=v, lo=lo, hi=hi, relative_to_MAD=v / a.mean()))
T = pd.DataFrame(rows); T.to_csv(EVAL / "training_membership_tests.csv", index=False)
for fl in ("SPICE 1.x inputs", "QM9"):
    P = T[T.membership == fl].pivot(index="model", columns="comparison", values="MAD_members_minus_nonmembers").reindex(MODELS)
    L = T[T.membership == fl].pivot(index="model", columns="comparison", values="lo").reindex(MODELS); H = T[T.membership == fl].pivot(index="model", columns="comparison", values="hi").reindex(MODELS)
    out = pd.DataFrame({c: [f"{P.loc[m, c]:+.2f} [{L.loc[m, c]:+.2f}, {H.loc[m, c]:+.2f}]" for m in MODELS] for c in ["unadjusted", "<= 9 heavy atoms, tiers A+ and A", "stratified by size, composition and tier"]}, index=[LABEL[m] for m in MODELS])
    print(f"\n=== MAD of members minus MAD of non-members: {fl} (kcal/mol, 95 % bootstrap interval)"); print(out.to_string())

# relative difference-in-differences against GFN2-xTB (stratified): (contrast_model / MAD_model) - (contrast_xtb / MAD_xtb), paired bootstrap on common molecules
print("\n=== stratified membership contrast relative to GFN2-xTB (each divided by the model's MAD; paired bootstrap)")
drows = []
for flag, fl in [("in_spice_v1_inputs", "SPICE 1.x inputs"), ("in_qm9", "QM9")]:
    for m in [x for x in MODELS if x != "xtb-gfn2"]:
        d = E[[m, "xtb-gfn2"]].dropna(); a = d[m].abs().values; x = d["xtb-gfn2"].abs().values; mem = B.loc[d.index, flag].values.astype(bool); st = B.loc[d.index, "stratum_m"].values
        def est(j):
            df = pd.DataFrame({"a": a[j] / a[j].mean(), "x": x[j] / x[j].mean(), "m": mem[j], "s": st[j]}); g = df.groupby(["s", "m"]).agg(a=("a", "mean"), x=("x", "mean"), n=("a", "size")).unstack("m").dropna()
            w = g["n"].sum(axis=1); return float((w * ((g["a"][True] - g["a"][False]) - (g["x"][True] - g["x"][False]))).sum() / w.sum())
        v = est(np.arange(len(a))); bs = [est(rng.integers(0, len(a), len(a))) for _ in range(1000)]
        drows.append(dict(membership=fl, model=LABEL[m], n=len(a), relative_contrast_minus_xtb=v, lo=np.percentile(bs, 2.5), hi=np.percentile(bs, 97.5)))
DD = pd.DataFrame(drows); DD.to_csv(EVAL / "training_membership_relative_to_xtb.csv", index=False); print(DD.to_string(index=False))
