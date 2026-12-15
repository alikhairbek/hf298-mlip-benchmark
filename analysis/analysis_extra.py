#!/usr/bin/env python3
"""Second-level analyses on the evaluated runs (benchmark v1.2).

1. Pairwise Pearson correlation and covariance of the cross-validated errors, all molecules and by tier.
2. Reference values contradicted by every model lineage (median of the three wB97M-trained lineages, ANI-1ccx and ANI-2x all beyond
   3 kcal/mol with the same sign): (a) on the screening reference, i.e. before the individual examination - the forty largest were examined
   against primary sources and their evidence category is recorded in build/reference_curation.csv; (b) on the curated reference.
3. Averages of weakly correlated lineages on the fluorine-free molecules.
4. Largest errors per model.
5. Vibrational consistency (zero-point energy relative to the median of three potentials) and the energy/vibration decomposition.
"""
import sys; from pathlib import Path as _P; sys.path.insert(0, str(_P(__file__).resolve().parent)); sys.path.insert(0, str(_P(__file__).resolve().parent.parent))
import numpy as np, pandas as pd
from core import *
import run_thermo_protocol as P
pd.set_option("display.width", 250); pd.set_option("display.float_format", "{:.2f}".format); pd.set_option("display.max_colwidth", 60)
B = benchmark().set_index("id"); E = pd.read_csv(EVAL / "errors_cv_wide.csv", index_col=0); ES = pd.read_csv(EVAL / "errors_cv_wide_screening.csv", index_col=0)
REP = ["uma-m", "aimnet2", "mace-off23-medium", "egret-1", "egret-1e", "ani-1ccx", "ani-2x", "xtb-gfn2"]
THR = 3.0

# ------------------------------------------------------------------ 1. correlation and covariance
for label, mask in [("all", B.evaluate), ("tier A+", B.tier == "A+"), ("tier A", B.tier == "A"), ("tiers A+ and A", B.tier.isin(["A+", "A"])), ("tier B", B.tier == "B")]:
    sub = E.loc[E.index.isin(B.index[mask & B.evaluate]), REP]; tag = label.replace(" ", "_").replace("+", "plus")
    sub.corr().to_csv(EVAL / f"error_correlation_pearson_{tag}.csv"); sub.cov().to_csv(EVAL / f"error_covariance_{tag}.csv")
    (sub.notna().astype(int).T @ sub.notna().astype(int)).to_csv(EVAL / f"error_correlation_n_{tag}.csv")
    if label in ("all", "tier A+", "tier B"): print(f"\n=== Pearson r of the cross-validated errors, {label} (pairwise; n = {len(sub)}, ANI-1ccx: {int(sub['ani-1ccx'].notna().sum())})\n" + sub.corr().round(2).to_string())

# ------------------------------------------------------------------ 2. contradicted reference values
def contradicted(Ex):
    F = pd.concat([Ex[["uma-m", "aimnet2", "mace-off23-medium"]].median(axis=1).rename("wB97M_lineages_median"), Ex["ani-1ccx"], Ex["ani-2x"]], axis=1)
    avail = F.notna().sum(axis=1); agree = (((F > THR).sum(axis=1) == avail) | ((F < -THR).sum(axis=1) == avail)) & (avail >= 2)
    C = B.loc[F.index[agree], ["name", "formula", "n_heavy", "tier", "n_values", "sources", "dHf_compilation_kcal", "dHf_ref_kcal", "reference_kind", "curation_action", "curation_category", "curation_basis", "curation_source"]].join(F)
    C = C.reindex(C.wB97M_lineages_median.abs().sort_values(ascending=False).index); C.insert(0, "rank", np.arange(1, len(C) + 1)); return C
CS = contradicted(ES); CS["examined"] = CS["rank"] <= 40
assert CS[CS.examined].curation_category.fillna("").ne("").all(), "every one of the forty largest contradictions must have an evidence category in reference_curation.csv"
CS["evidence"] = CS.curation_category.fillna("").replace("", "not examined individually"); CS.to_csv(EVAL / "contradicted_reference_values_screening.csv")
CC = contradicted(E); CC["evidence"] = CC.curation_category.fillna("").replace("", "not examined individually"); CC.to_csv(EVAL / "contradicted_reference_values.csv")
grp = lambda s: s.str.split(":").str[0].str.strip()
print(f"\n=== contradicted reference values (all lineages beyond {THR} kcal/mol, same sign)")
print(f"screening reference (n = {len(ES)}): {len(CS)} contradicted; by tier {CS.tier.value_counts().to_dict()}; single value: {int((CS.n_values == 1).sum())}; |deviation| of rank 40: {abs(CS.wB97M_lineages_median.iloc[39]):.1f}")
print("the forty largest, by evidence category and action:"); print(CS[CS.examined].groupby(["curation_category", "curation_action"]).size().to_string())
print(f"curated reference (n = {len(E)}): {len(CC)} contradicted; by tier {CC.tier.value_counts().to_dict()}; single value: {int((CC.n_values == 1).sum())}; examined individually: {int((CC.evidence != 'not examined individually').sum())}; "
      f"by evidence: {grp(CC.evidence).value_counts().to_dict()}")
flow = pd.DataFrame([
    dict(step="closed-shell H/C/N/O/F molecules of the compilation with a structure", n=len(B)),
    dict(step="not evaluated: elemental reference states", n=int(B.exclude_reason.fillna("").str.startswith("elemental").sum())),
    dict(step="not evaluated: multi-fragment SMILES", n=int(B.exclude_reason.fillna("").str.startswith("multi-fragment").sum())),
    dict(step="not evaluated: discordant values without a majority (tier X)", n=int(B.exclude_reason.fillna("").str.startswith("discordant").sum())),
    dict(step="not evaluated: no model runs", n=int(B.exclude_reason.fillna("").str.startswith("ATcT value available").sum())),
    dict(step="not evaluated: structure-value mismatch or ambiguous structure (structure audit)", n=int(B.curation_category.fillna("").isin(["structure-value mismatch", "ambiguous structure"]).sum())),
    dict(step="screening set (compilation and ATcT values)", n=len(ES)),
    dict(step="  contradicted by every model lineage", n=len(CS)),
    dict(step="  forty largest contradictions examined against primary sources", n=int(CS.examined.sum())),
    dict(step="    i: independent evidence, reference replaced", n=int((CS.examined & (CS.curation_action == "replace")).sum())),
    dict(step="    i: independent or documentary evidence, entry excluded", n=int((CS.examined & (CS.curation_action == "exclude")).sum())),
    dict(step="    compiled value confirmed by independent measurements (model error)", n=int((CS.examined & CS.curation_category.fillna("").str.startswith("confirmed")).sum())),
    dict(step="    ii: additivity only (kept, flagged)", n=int((CS.examined & CS.curation_category.fillna("").str.startswith("ii:")).sum())),
    dict(step="    iii: unresolved (kept, flagged)", n=int((CS.examined & CS.curation_category.fillna("").str.startswith("iii:")).sum())),
    dict(step="evaluation set (curated)", n=int(B.evaluate.sum())),
    dict(step="  contradicted by every model lineage on the curated reference", n=len(CC)),
    dict(step="  of these, examined individually", n=int((CC.evidence != "not examined individually").sum()))])
flow.to_csv(EVAL / "flow_of_entries.csv", index=False); print("\nflow of entries:"); print(flow.to_string(index=False))
T40 = CS[CS.examined].copy(); T40["model_value"] = T40.dHf_compilation_kcal.where(T40.reference_kind.str.startswith("replaced") | (T40.curation_action == "exclude"), T40.dHf_ref_kcal)
T40.to_csv(EVAL / "forty_largest_contradictions.csv")

# ------------------------------------------------------------------ 3. averages of weakly correlated lineages (fluorine-free molecules)
ev = {m: pd.read_csv(EVAL / f"{m}_evaluated.csv").set_index("id") for m in MODELS}
ids = E[["uma-m", "ani-1ccx"]].dropna().index; res = []
def ens(name, ms):
    e = sum(E.loc[ids, m] for m in ms).values / len(ms); d = metrics(e); lo, hi = boot_ci(e, "u95", nboot=4000)
    a = e[(B.tier.reindex(ids) == "A+").values]; res.append(dict(predictor=name, n=len(e), u95=d["u95"], u95_lo=lo, u95_hi=hi, MAD=d["MAD"], MSD=d["MSD"], u95_Aplus=metrics(a)["u95"], MAD_Aplus=metrics(a)["MAD"]))
for name, ms in [("UMA-m", ["uma-m"]), ("AIMNet2", ["aimnet2"]), ("ANI-1ccx", ["ani-1ccx"]), ("mean of UMA-m and ANI-1ccx", ["uma-m", "ani-1ccx"]), ("mean of UMA-m and AIMNet2", ["uma-m", "aimnet2"]),
                 ("mean of UMA-m, AIMNet2 and MACE-OFF23 medium", ["uma-m", "aimnet2", "mace-off23-medium"]), ("mean of UMA-m, AIMNet2 and ANI-1ccx", ["uma-m", "aimnet2", "ani-1ccx"])]: ens(name, ms)
ENS = pd.DataFrame(res); ENS.to_csv(EVAL / "ensembles_fluorine_free.csv", index=False); print("\n=== averages of lineages, fluorine-free molecules\n" + ENS.to_string(index=False))

# ------------------------------------------------------------------ 4. largest errors
for mod in ["uma-m", "aimnet2", "mace-off23-medium", "egret-1", "egret-1e", "ani-1ccx", "ani-2x"]:
    w = E[mod].abs().sort_values(ascending=False).head(15).index; T = B.loc[w, ["name", "formula", "dHf_ref_kcal", "tier", "n_values", "curation_category"]].join(E.loc[w, REP]); T.to_csv(EVAL / f"top15_errors_{mod}.csv")
tA = E.loc[E.index.isin(B.index[B.tier == "A+"]), "uma-m"]; w = tA.abs().sort_values(ascending=False).head(12).index
print("\n=== largest errors of UMA-m on tier A+\n" + B.loc[w, ["name", "formula", "dHf_ref_kcal"]].join(E.loc[w, ["uma-m", "aimnet2", "mace-off23-medium", "ani-1ccx"]]).to_string())

# ------------------------------------------------------------------ 5. vibrational consistency and energy/vibration decomposition
MG = {m: load_model(m).set_index("id") for m in MODELS}; J = {m: raw_records(m) for m in ["uma-m", "egret-1", "egret-1e", "mace-off23-medium", "aimnet2"]}
ok = [i for i in B.index[B.evaluate] if all(i in MG[m].index for m in ["uma-m", "mace-off23-medium", "aimnet2"])]
ref = pd.concat([MG[m].zpve.reindex(ok) for m in ["uma-m", "mace-off23-medium", "aimnet2"]], axis=1).median(axis=1); zrows = []
for m in MODELS:
    r = (MG[m].zpve.reindex(ok) / ref).dropna()
    zrows.append(dict(model=LABEL[m], n=len(r), median_ratio=r.median(), pct_gt2=100 * np.mean(np.abs(r - 1) > 0.02), pct_gt5=100 * np.mean(np.abs(r - 1) > 0.05), pct_gt10=100 * np.mean(np.abs(r - 1) > 0.10)))
Z = pd.DataFrame(zrows); Z.to_csv(EVAL / "zpve_consistency.csv", index=False); print("\n=== zero-point energy relative to the median of UMA-m, MACE-OFF23 medium and AIMNet2\n" + Z.to_string(index=False))
def hybrid(mE, mV):
    rows = []
    for i in B.index[B.evaluate]:
        a = J[mE].get(i, {})
        if a.get("E_model_kcal") is None or i not in MG[mV].index or i not in MG[mE].index: continue
        rec = dict(counts=a["counts"], E_model_kcal=a["E_model_kcal"], zpve=MG[mV].zpve[i], H298_minus_E=MG[mV].H298_minus_E[i]); rows.append(dict(id=i, dHf298_raw=P.dHf_from_record(rec, a["atom_E_kcal"])[0]))
    H = pd.DataFrame(rows).merge(B[ELS + ["dHf_ref_kcal", "tier"]].reset_index(), on="id"); e = cv_errors(H); d = metrics(e); a = metrics(e[(H.tier == "A+").values])
    return dict(electronic_energy=LABEL[mE], vibrational_terms=LABEL[mV], n=d["n"], u95=d["u95"], MAD=d["MAD"], MedAD=d["MedAD"], u95_Aplus=a["u95"], MAD_Aplus=a["MAD"])
HY = pd.DataFrame([hybrid(a, b) for a, b in [("egret-1e", "egret-1e"), ("egret-1e", "uma-m"), ("egret-1e", "egret-1"), ("egret-1", "egret-1"), ("egret-1", "uma-m"), ("uma-m", "uma-m"), ("uma-m", "egret-1e"),
                                             ("mace-off23-medium", "mace-off23-medium"), ("mace-off23-medium", "uma-m"), ("aimnet2", "aimnet2"), ("aimnet2", "uma-m")]])
HY.to_csv(EVAL / "hybrid_energy_vibration_check.csv", index=False); print("\n=== energy / vibration decomposition (cross-validated atom equivalents)\n" + HY.to_string(index=False))
