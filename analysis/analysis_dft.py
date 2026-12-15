#!/usr/bin/env python3
"""The parent functional against its potential: wB97M-V/def2-TZVPD (PySCF / GPU4PySCF) on the structures of the UMA-m runs.

Data: raw_results/dft_wb97mv_def2tzvpd/dft_sp.jsonl (single points at the UMA-m geometries, GPU), dft_sp_cpu.jsonl (same level, CPU, for the
molecules the GPU run did not reach), dft_optfreq.jsonl (re-optimisation and harmonic frequencies at the DFT level, small ATcT-tier molecules).

1. Fidelity of UMA-m to the functional: total energies and electronic atomisation energies at identical geometries.
2. Enthalpies of formation from the DFT energies with the same conventions as for the potentials (UMA-m geometry, zero-point energy and
   enthalpy increment): raw atomisation route, with and without atomic spin-orbit corrections, and cross-validated atom equivalents;
   every potential is re-evaluated on the same molecules with the same folds.
3. Full DFT protocol (own geometry and frequencies) on the small molecules: geometry relaxation energy, frequencies, zero-point energies.
"""
import sys; from pathlib import Path as _P; sys.path.insert(0, str(_P(__file__).resolve().parent)); sys.path.insert(0, str(_P(__file__).resolve().parent.parent))
import json, numpy as np, pandas as pd
from core import *
import run_thermo_protocol as P
pd.set_option("display.width", 260); pd.set_option("display.float_format", "{:.2f}".format); pd.set_option("display.max_colwidth", 50)
HA = 627.5094740631; KJ = 1 / 4.184; RT = 8.617333262e-5 * 298.15 * 23.060548; CM = 23.060548 / 8065.54
SO = {"H": 0.0, "C": 0.14e-3 * HA, "N": 0.0, "O": 0.36e-3 * HA, "F": 0.61e-3 * HA}     # atomic spin-orbit corrections (kcal/mol) that lower the atomic energies: 0.14, 0.36, 0.61 mEh (Curtiss et al., J. Chem. Phys. 1998, 109, 7764)
D = ROOT / "raw_results" / "dft_wb97mv_def2tzvpd"; B = benchmark().set_index("id"); EL = list("HCNOF")
sp = {}
for f in ("dft_sp.jsonl", "dft_sp_cpu.jsonl"):
    if (D / f).exists():
        for l in open(D / f):
            if l.strip():
                r = json.loads(l); r["engine"] = "GPU4PySCF, self-consistent VV10" if f == "dft_sp.jsonl" else "PySCF (CPU), VV10 evaluated once"; sp.setdefault(r["id"], r)
EA = {e: sp[f"atom_{e}"]["e_tot_ha"] * HA for e in EL}; assert all(r["converged"] for r in sp.values())
U = load_model("uma-m").set_index("id"); UR = raw_records("uma-m"); EAU = {}
for _r in UR.values(): EAU.update({k: v for k, v in _r.get("atom_E_kcal", {}).items() if v is not None})
ids = [i for i in B.index if i in sp and i in U.index and bool(B.evaluate.get(i, False))]          # benchmark order, so that bootstrap intervals agree with evaluate_models.py
T = B.loc[ids, ["name", "formula", "tier", "n_heavy", "dHf_ref_kcal", "unc_ref_kcal"] + ELS].copy(); N = T[ELS].values.astype(float); nat = T[ELS].sum(axis=1).values
T["engine"] = [sp[i]["engine"] for i in ids]; T["E_dft"] = [sp[i]["e_tot_ha"] * HA for i in ids]; T["E_uma"] = U.E_model_kcal.reindex(ids).values
T["TAEe_dft"] = N @ np.array([EA[e] for e in EL]) - T.E_dft; T["TAEe_uma"] = N @ np.array([EAU[e] for e in EL]) - T.E_uma
T["d_total"] = T.E_uma - T.E_dft; T["d_TAEe"] = T.TAEe_uma - T.TAEe_dft
c = lstsq(N, T.d_total.values); T["d_total_residual"] = T.d_total - N @ c
print(f"=== 1. UMA-m 1.1 against wB97M-V/def2-TZVPD at identical geometries: {len(T)} molecules ({T.tier.value_counts().to_dict()}); engines {T.engine.value_counts().to_dict()}; up to {int(nat.max())} atoms")
print("isolated atoms, E(UMA-m) - E(DFT), kcal/mol:", {e: round(EAU[e] - EA[e], 2) for e in EL})
print("total energies, E(UMA-m) - E(DFT): element-wise offsets of a least-squares fit, kcal/mol per atom:", dict(zip(EL, np.round(c, 3))))
rows = []
for lab, m in [("all", np.ones(len(T), bool)), ("tier A+", (T.tier == "A+").values), ("tier A", (T.tier == "A").values), ("<= 4 heavy atoms", (T.n_heavy <= 4).values), ("5-7 heavy atoms", ((T.n_heavy >= 5) & (T.n_heavy <= 7)).values), (">= 8 heavy atoms", (T.n_heavy >= 8).values)]:
    a, b, r = T.d_total.values[m], T.d_TAEe.values[m], T.d_total_residual.values[m]
    rows.append(dict(subset=lab, n=int(m.sum()), total_energy_MSD=a.mean(), total_energy_RMSD=np.sqrt((a ** 2).mean()), TAEe_MSD=b.mean(), TAEe_RMSD=np.sqrt((b ** 2).mean()), TAEe_MAD=np.abs(b).mean(), TAEe_max_abs=np.abs(b).max(),
                     TAEe_per_atom_RMSD=np.sqrt(((b / nat[m]) ** 2).mean()), after_element_offsets_RMSD=np.sqrt((r ** 2).mean()), after_element_offsets_MAD=np.abs(r).mean(), after_element_offsets_max_abs=np.abs(r).max()))
F1 = pd.DataFrame(rows); F1.to_csv(EVAL / "dft_vs_uma_energy_summary.csv", index=False); print(F1.to_string(index=False))
w = T.d_total_residual.abs().sort_values(ascending=False).head(10).index
print("largest residuals of UMA-m against the functional after element offsets:"); print(T.loc[w, ["name", "formula", "tier", "d_TAEe", "d_total_residual"]].to_string())

# ---------------------------------------------------------------- 2. enthalpies of formation with the conventions of the potentials
zp, th = U.zpve.reindex(ids).values, U.thermal.reindex(ids).values
base = N @ np.array([P.DHF0_ATOM[e] for e in EL]) - N @ np.array([P.H298_ELEM[e] for e in EL]) + zp + th          # dfH(298.15 K) = base - TAEe
so = N @ np.array([SO[e] for e in EL]); ref = T.dHf_ref_kcal.values
T["dHf_dft_raw"] = base - T.TAEe_dft; T["err_dft_raw"] = T.dHf_dft_raw - ref; T["err_dft_raw_SO"] = T.err_dft_raw + so
T["err_uma_raw"] = base - T.TAEe_uma - ref; T["err_uma_raw_SO"] = T.err_uma_raw + so
fo = folds(ids)
def cv(raw):
    X = T[ELS + ["dHf_ref_kcal"]].copy(); X["dHf298_raw"] = np.asarray(raw); X["id"] = ids; X = X.reset_index(drop=True)
    e = np.full(len(X), np.nan); Nn = X[ELS].values.astype(float); y = (X.dHf_ref_kcal - X.dHf298_raw).values
    for k in np.unique(fo):
        te = fo == k; cc = lstsq(Nn[~te], y[~te]); e[te] = -(y[te] - Nn[te] @ cc)
    return e, lstsq(Nn, y)
T["err_dft_AE"], cD = cv(T.dHf_dft_raw.values); print("\n=== 2. enthalpies of formation, same molecules and folds")
print("atom equivalents fitted to the DFT route (kcal/mol per atom):", dict(zip(EL, np.round(cD, 2))), "| atomic spin-orbit terms:", {e: round(SO[e], 3) for e in EL})
routes = {"wB97M-V/def2-TZVPD, raw atomisation": "err_dft_raw", "wB97M-V/def2-TZVPD, raw atomisation + atomic spin-orbit": "err_dft_raw_SO", "wB97M-V/def2-TZVPD, atom equivalents": "err_dft_AE",
          "UMA-m 1.1, raw atomisation": "err_uma_raw", "UMA-m 1.1, raw atomisation + atomic spin-orbit": "err_uma_raw_SO"}
for m in MODELS:
    Mm = load_model(m).set_index("id")
    if not set(ids) <= set(Mm.index[Mm.dHf298_raw.notna()]):
        sub = [i for i in ids if i in Mm.index and np.isfinite(Mm.dHf298_raw.get(i, np.nan))]
    else: sub = ids
    col = f"err_{m}_AE"; T[col] = np.nan
    X = Mm.loc[sub]; Nn = X[ELS].values.astype(float); y = (B.dHf_ref_kcal.reindex(sub) - X.dHf298_raw).values; ff = folds(sub); e = np.full(len(sub), np.nan)
    for k in np.unique(ff):
        te = ff == k; e[te] = -(y[te] - Nn[te] @ lstsq(Nn[~te], y[~te]))
    T.loc[sub, col] = e; routes[f"{LABEL[m]}, atom equivalents"] = col
T.to_csv(EVAL / "dft_per_molecule.csv")
srow = []
for lab, m in [("tier A+", (T.tier == "A+").values), ("tier A", (T.tier == "A").values), ("all", np.ones(len(T), bool))]:
    for name, col in routes.items():
        e = T[col].values[m]; e = e[np.isfinite(e)]
        if len(e) < 5: continue
        d = metrics(e); lo, hi = boot_ci(e, "u95")
        srow.append(dict(subset=lab, route=name, n=d["n"], u95=d["u95"], u95_lo=lo, u95_hi=hi, P95=d["P95"], MAD=d["MAD"], MSD=d["MSD"], MaxAD=d["MaxAD"]))
S2 = pd.DataFrame(srow); S2.to_csv(EVAL / "dft_enthalpy_summary.csv", index=False)
for lab in ("tier A+", "tier A"): print(f"--- {lab}"); print(S2[S2.subset == lab].drop(columns="subset").to_string(index=False))
prow = []
for lab, m in [("tier A+", (T.tier == "A+").values), ("tier A", (T.tier == "A").values)]:
    for a, b, name in [("err_uma_raw", "err_dft_raw", "raw atomisation: UMA-m minus DFT"), ("err_uma-m_AE", "err_dft_AE", "atom equivalents: UMA-m minus DFT"), ("err_aimnet2_AE", "err_dft_AE", "atom equivalents: AIMNet2 minus DFT"),
                       ("err_mace-off23-medium_AE", "err_dft_AE", "atom equivalents: MACE-OFF23 medium minus DFT")]:
        x, y = T[a].values[m], T[b].values[m]; dd = boot_diff(x, y, "u95"); dm = boot_diff(x, y, "MAD")
        prow.append(dict(subset=lab, comparison=name, n=int(m.sum()), du95=dd[0], du95_lo=dd[1], du95_hi=dd[2], dMAD=dm[0], dMAD_lo=dm[1], dMAD_hi=dm[2], pearson_r=float(np.corrcoef(x, y)[0, 1]),
                         RMS_of_difference=float(np.sqrt(((x - y) ** 2).mean())), max_abs_difference=float(np.abs(x - y).max())))
PD_ = pd.DataFrame(prow); PD_.to_csv(EVAL / "dft_paired_comparisons.csv", index=False); print("\npaired comparisons on identical molecules:"); print(PD_.to_string(index=False))
tA = T[T.tier == "A+"]; w = tA.err_dft_raw_SO.abs().sort_values(ascending=False).head(12).index
print("\nlargest errors of the functional itself on the ATcT tier (raw atomisation + spin-orbit), with UMA-m beside it:")
print(tA.loc[w, ["name", "formula", "dHf_ref_kcal", "err_dft_raw_SO", "err_uma_raw_SO", "err_dft_AE", "err_uma-m_AE"]].to_string())

# ---------------------------------------------------------------- 3. full DFT protocol on the small molecules
OF = [json.loads(l) for l in open(D / "dft_optfreq.jsonl")] if (D / "dft_optfreq.jsonl").exists() else []
def vib(freqs):
    f = np.maximum(np.abs(np.asarray(freqs, float)), 50.0) * CM; return 0.5 * f.sum(), (f / np.expm1(f / RT)).sum()
orow = []
for r in OF:
    i = r["id"]
    if i not in T.index or r.get("freqs_cm") is None: continue
    fd = np.sort(np.asarray(r["freqs_cm"], float)); fu = np.sort(np.maximum(np.asarray(UR[i]["freqs_cm"], float), 0.0)); lin = U.geometry[i] == "linear"
    if len(fd) != len(fu): continue
    z, t = vib(fd); t += (3.5 if lin else 4.0) * RT; Eopt = r["e_opt_ha"] * HA; cnt = T.loc[i, ELS].values.astype(float)
    full = cnt @ np.array([P.DHF0_ATOM[e] for e in EL]) - cnt @ np.array([P.H298_ELEM[e] for e in EL]) - (cnt @ np.array([EA[e] for e in EL]) - Eopt) + z + t
    pa, pb = np.asarray(UR[i]["positions"], float), np.asarray(r["positions_opt"], float); pa = pa - pa.mean(0); pb = pb - pb.mean(0)
    Uu, s, Vt = np.linalg.svd(pa.T @ pb); dsg = np.sign(np.linalg.det(Uu @ Vt)); R = Uu @ np.diag([1, 1, dsg]) @ Vt; rmsd = float(np.sqrt(((pa @ R - pb) ** 2).sum(1).mean()))
    orow.append(dict(id=i, name=r["name"], n_atoms=r["n_atoms"], hessian=r.get("hessian"), opt_steps=r["opt_steps"], relaxation_energy=T.E_dft[i] - Eopt, rmsd_geometry_A=rmsd, n_imag_dft=int((fd < 0).sum()),
                     zpve_dft=z, zpve_uma=U.zpve[i], d_zpve=U.zpve[i] - z, increment_dft=t, increment_uma=U.thermal[i], d_increment=U.thermal[i] - t,
                     freq_MAD_cm=float(np.abs(fu - fd).mean()), freq_max_abs_cm=float(np.abs(fu - fd).max()), freq_MSD_cm=float((fu - fd).mean()), lowest_dft_cm=float(fd.min()), lowest_uma_cm=float(fu.min()),
                     err_dft_full=full - T.dHf_ref_kcal[i], err_dft_at_uma_geometry_and_vibrations=T.err_dft_raw[i], err_uma_raw=T.err_uma_raw[i], so=float(cnt @ np.array([SO[e] for e in EL]))))
O = pd.DataFrame(orow).set_index("id"); O.to_csv(EVAL / "dft_optfreq_comparison.csv")
if len(O):
    print(f"\n=== 3. re-optimisation and frequencies at the DFT level: {len(O)} molecules of the ATcT tier with up to {int(O.n_atoms.max())} atoms; Hessian: {O.hessian.value_counts().to_dict()}")
    q = lambda x: f"mean {x.mean():+.3f}, RMS {np.sqrt((x ** 2).mean()):.3f}, max abs {x.abs().max():.3f}"
    print("energy lowering on re-optimisation from the UMA-m geometry (kcal/mol):", q(O.relaxation_energy), "| optimisation steps: median", int(O.opt_steps.median()), "max", int(O.opt_steps.max()), "| zero steps:", int((O.opt_steps == 0).sum()))
    print("Cartesian RMSD of the geometries (A):", f"median {O.rmsd_geometry_A.median():.4f}, max {O.rmsd_geometry_A.max():.4f}")
    print("zero-point energy, UMA-m - DFT (kcal/mol):", q(O.d_zpve), "| relative:", f"mean {100 * (O.d_zpve / O.zpve_dft).mean():+.2f} %, RMS {100 * np.sqrt(((O.d_zpve / O.zpve_dft) ** 2).mean()):.2f} %")
    print("enthalpy increment H(298.15 K) - H(0 K), UMA-m - DFT (kcal/mol):", q(O.d_increment))
    print("harmonic wavenumbers, UMA-m - DFT (cm-1), per molecule: mean absolute deviation: median", round(O.freq_MAD_cm.median(), 1), "| 90th percentile", round(O.freq_MAD_cm.quantile(0.9), 1), "| largest single deviation", round(O.freq_max_abs_cm.max(), 1),
          "| imaginary modes at the DFT level:", int((O.n_imag_dft > 0).sum()), "molecules")
    d = O.err_dft_full - O.err_dft_at_uma_geometry_and_vibrations
    print("enthalpy of formation, full DFT protocol minus DFT energy with UMA-m geometry and vibrations (kcal/mol):", q(d))
    fr = []
    for name, e in [("wB97M-V/def2-TZVPD, own geometry and frequencies, raw atomisation", O.err_dft_full), ("the same + atomic spin-orbit", O.err_dft_full + O.so), ("wB97M-V/def2-TZVPD energy, UMA-m geometry and vibrations, raw", O.err_dft_at_uma_geometry_and_vibrations),
                    ("UMA-m 1.1, raw atomisation", O.err_uma_raw), ("UMA-m 1.1, raw atomisation + atomic spin-orbit", O.err_uma_raw + O.so)]:
        dd = metrics(e.values); lo, hi = boot_ci(e.values, "u95"); fr.append(dict(route=name, n=dd["n"], u95=dd["u95"], u95_lo=lo, u95_hi=hi, MAD=dd["MAD"], MSD=dd["MSD"], MaxAD=dd["MaxAD"]))
    FR = pd.DataFrame(fr); FR.to_csv(EVAL / "dft_full_protocol_summary.csv", index=False); print(FR.to_string(index=False))
    print("largest zero-point differences:"); print(O.reindex(O.d_zpve.abs().sort_values(ascending=False).index).head(6)[["name", "n_atoms", "zpve_dft", "d_zpve", "freq_max_abs_cm", "relaxation_energy"]].to_string())
gpu = pd.DataFrame([r for i, r in sp.items() if not i.startswith("atom_") and "GPU" in r["engine"]])
print(f"\ncost: {len(gpu)} GPU single points in {gpu.seconds.sum() / 3600:.2f} h (median {gpu.seconds.median():.0f} s, largest {gpu.seconds.max():.0f} s); optimisation + frequencies of {len(OF)} molecules in {sum(r['seconds'] for r in OF) / 3600:.2f} h")
tU = U.seconds.reindex(gpu.id).sum() / 3600; print(f"UMA-m protocol (conformers, optimisation, frequencies) for the same {len(gpu)} molecules: {tU:.2f} GPU h; single DFT energies alone: {gpu.seconds.sum() / 3600:.2f} GPU h")
