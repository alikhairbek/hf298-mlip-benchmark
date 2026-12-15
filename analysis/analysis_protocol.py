#!/usr/bin/env python3
"""Sensitivity of the thermochemistry protocol and an alternative reaction route (benchmark v1.2).

1. RRHO variants computed from the stored harmonic frequencies of every run: low-frequency floor 50 -> 100 cm^-1, quasi-RRHO enthalpy
   (damped interpolation between harmonic oscillator and free rotor), free-rotor limit for all modes below 100 cm^-1, uniform scaling of the
   zero-point energy (anharmonicity), exclusion of molecules with a residual imaginary mode or with floored modes.
2. Enthalpy increments [H(298.15 K) - H(0 K)] of the models against the increments implied by ATcT (difference of the 298.15 K and 0 K enthalpies
   of formation plus the increments of the elements in their reference states).
3. Conformational contribution to the enthalpy at 298.15 K from the conformer-specific entries of ATcT.
4. Bond-separation (isodesmic, CBH-1) route with ATcT reference values for the fragments: needs neither atomic energies nor fitted parameters.
5. Drift of the signed error with molecular size, by tier.
"""
import sys; from pathlib import Path as _P; sys.path.insert(0, str(_P(__file__).resolve().parent))
import numpy as np, pandas as pd
from collections import Counter
from core import *
from rdkit import Chem, RDLogger
RDLogger.DisableLog("rdApp.*")
pd.set_option("display.width", 260); pd.set_option("display.float_format", "{:.2f}".format); pd.set_option("display.max_colwidth", 60)

KCAL_EV = 23.060548; RT = 8.617333262e-5 * 298.15 * KCAL_EV      # kcal/mol at 298.15 K
CM = KCAL_EV / 8065.54                                           # kcal/mol per cm^-1
KJ = 1 / 4.184
H298_ELEM = {"H": 8.468 / 2 * KJ, "C": 1.050 * KJ, "N": 8.670 / 2 * KJ, "O": 8.680 / 2 * KJ, "F": 8.825 / 2 * KJ}   # [H(298.15 K) - H(0 K)] per atom of the element in its reference state
B = benchmark().set_index("id")
SHOW = ["uma-m", "aimnet2", "mace-off23-medium", "egret-1", "ani-1ccx", "egret-1e", "ani-2x", "xtb-gfn2"]

# ---------------------------------------------------------------------------------------------------------------- 1. RRHO variants
def vib_enthalpy(f, variant="base"):
    """zero-point and thermal vibrational enthalpy (kcal/mol) of the stored modes f (cm^-1; residual imaginary modes are stored as magnitudes,
    modes below 50 cm^-1 are stored as 50)"""
    f = np.maximum(np.asarray(f, float), 50.0)                # the floor of the protocol (records of the first notebook version store the unfloored values)
    if variant == "floor100": f = np.maximum(f, 100.0)
    e = f * CM; zp = 0.5 * e; th = e / np.expm1(e / RT)
    if variant in ("base", "floor100"): return zp.sum() + th.sum()
    if variant == "qRRHO":                 # w = 1 / (1 + (100 cm^-1 / nu)^4); H = w H_HO + (1 - w) RT/2   (Li, Gomes, Sharada, Bell, Head-Gordon, J. Phys. Chem. C 2015, 119, 1840)
        w = 1.0 / (1.0 + (100.0 / f) ** 4); return (w * (zp + th) + (1 - w) * 0.5 * RT).sum()
    if variant == "free_rotor_below_100":  # every mode below 100 cm^-1 treated as a free rotor: RT/2, no zero-point energy
        low = f < 100.0; return (zp + th)[~low].sum() + low.sum() * 0.5 * RT
    raise ValueError(variant)

VARIANTS = [("floor 100 cm-1 instead of 50", "floor100"), ("quasi-RRHO enthalpy (HO/free-rotor interpolation, w0 = 100 cm-1)", "qRRHO"),
            ("free rotor (RT/2) for every mode below 100 cm-1", "free_rotor_below_100")]
rows, per_mol = [], {}
for m in MODELS:
    M = load_model(m); M = M[M.evaluate].copy().reset_index(drop=True); rec = raw_records(m)
    hb = np.array([vib_enthalpy(rec[i]["freqs_cm"]) for i in M.id])
    rigid = np.where(M.geometry == "linear", 3.5, 4.0) * RT                 # translation 3/2 RT + rotation (RT | 3/2 RT) + pV = RT
    assert np.abs(hb + rigid - M.H298_minus_E.values).max() < 5e-3, m       # the stored increments are reproduced
    e0 = cv_errors(M); A = (M.tier == "A+").values; nrot = M.n_rot.values
    base = dict(model=m, variant="protocol as used (floor 50 cm-1, harmonic)", n=len(M), **{k: metrics(e0)[k] for k in ("u95", "MAD", "MSD")},
                u95_Aplus=metrics(e0[A])["u95"], MAD_Aplus=metrics(e0[A])["MAD"], MSD_Aplus=metrics(e0[A])["MSD"], mean_shift=0.0, max_abs_shift=0.0, rms_change_of_cv_error=0.0, max_change_of_cv_error=0.0)
    rows.append(base); D = pd.DataFrame({"id": M.id, "base": e0})
    def variant(label, d, sub=None):
        X = M.copy(); X["dHf298_raw"] = X.dHf298_raw + d
        if sub is not None: X = X[sub].reset_index(drop=True)
        e = cv_errors(X); a = (X.tier == "A+").values; ref = e0 if sub is None else e0[sub]
        rows.append(dict(model=m, variant=label, n=len(X), **{k: metrics(e)[k] for k in ("u95", "MAD", "MSD")}, u95_Aplus=metrics(e[a])["u95"], MAD_Aplus=metrics(e[a])["MAD"], MSD_Aplus=metrics(e[a])["MSD"],
                         mean_shift=float(np.mean(d if sub is None else d[sub])), max_abs_shift=float(np.max(np.abs(d if sub is None else d[sub]))),
                         rms_change_of_cv_error=float(np.sqrt(np.mean((e - ref) ** 2))), max_change_of_cv_error=float(np.max(np.abs(e - ref))),
                         mean_shift_rot0_1=float(np.mean((d if sub is None else d[sub])[(X.n_rot <= 1).values])), mean_shift_rot5plus=float(np.mean((d if sub is None else d[sub])[(X.n_rot >= 5).values]))))
        if sub is None: D[label] = e
    for label, v in VARIANTS: variant(label, np.array([vib_enthalpy(rec[i]["freqs_cm"], v) for i in M.id]) - hb)
    for lam in (0.99, 0.98): variant(f"zero-point energy scaled by {lam}", (lam - 1.0) * M.zpve.values)
    zero = np.zeros(len(M))
    variant("molecules with a residual imaginary mode excluded", zero, sub=(M.n_imag == 0).values)
    variant("molecules with a mode at the 50 cm-1 floor excluded", zero, sub=(M.n_floor_modes == 0).values)
    rows.append(dict(model=m, variant="only molecules with a residual imaginary mode (errors of the protocol as used)", n=int((M.n_imag > 0).sum()), **{k: metrics(e0[(M.n_imag > 0).values])[k] for k in ("u95", "MAD", "MSD")}))
    per_mol[m] = D
V = pd.DataFrame(rows); V.to_csv(EVAL / "protocol_rrho_variants.csv", index=False)
print("=== 1. RRHO variants (cross-validated atom-equivalent route; kcal/mol)")
for m in ["uma-m", "aimnet2", "mace-off23-medium", "egret-1e", "xtb-gfn2"]:
    print(f"--- {LABEL[m]}"); print(V[V.model == m][["variant", "n", "u95", "MAD", "MSD", "u95_Aplus", "MAD_Aplus", "MSD_Aplus", "mean_shift", "mean_shift_rot0_1", "mean_shift_rot5plus", "max_abs_shift", "rms_change_of_cv_error", "max_change_of_cv_error"]].to_string(index=False))
print("\nlargest RMS change of the cross-validated error over all ten models, by variant:")
print(V.groupby("variant", sort=False).rms_change_of_cv_error.max().round(3).to_string())

# raw route of UMA-m under the same variants (no atom equivalents to absorb an additive shift)
M = load_model("uma-m"); M = M[M.evaluate].copy().reset_index(drop=True); rec = raw_records("uma-m"); hb = np.array([vib_enthalpy(rec[i]["freqs_cm"]) for i in M.id]); A = (M.tier == "A+").values
rr = [dict(variant="protocol as used", **{k: metrics((M.dHf298_raw - M.dHf_ref_kcal).values)[k] for k in ("u95", "MAD", "MSD")}, u95_Aplus=metrics((M.dHf298_raw - M.dHf_ref_kcal).values[A])["u95"], MSD_Aplus=metrics((M.dHf298_raw - M.dHf_ref_kcal).values[A])["MSD"])]
for label, d in [(l, np.array([vib_enthalpy(rec[i]["freqs_cm"], v) for i in M.id]) - hb) for l, v in VARIANTS] + [(f"zero-point energy scaled by {lam}", (lam - 1) * M.zpve.values) for lam in (0.99, 0.98)]:
    e = (M.dHf298_raw + d - M.dHf_ref_kcal).values; rr.append(dict(variant=label, **{k: metrics(e)[k] for k in ("u95", "MAD", "MSD")}, u95_Aplus=metrics(e[A])["u95"], MSD_Aplus=metrics(e[A])["MSD"]))
RR = pd.DataFrame(rr); RR.to_csv(EVAL / "protocol_rrho_variants_raw_route_uma-m.csv", index=False)
print("\nraw atomisation route of UMA-m (no fitted parameter) under the same variants:"); print(RR.to_string(index=False))

# ---------------------------------------------------------------------------------------------------------------- 2. increments against ATcT
print("\n=== 2. enthalpy increment [H(298.15 K) - H(0 K)]: model RRHO minus the increment implied by ATcT TN 1.228 (tier A+, kcal/mol)")
inc_rows, INC = [], None
for m in SHOW:
    M = load_model(m); M = M[M.evaluate & (M.tier == "A+") & M.atct_dHf0_kJ.notna()].copy().reset_index(drop=True); rec = raw_records(m)
    atct = (M.atct_dHf298_kJ - M.atct_dHf0_kJ) * KJ + sum(M[f"n_{e}"] * H298_ELEM[e] for e in "HCNOF")
    d = (M.thermal - atct).values
    dq = np.array([vib_enthalpy(rec[i]["freqs_cm"], "qRRHO") - vib_enthalpy(rec[i]["freqs_cm"]) for i in M.id])
    zq = dq                                                   # change of H(298.15 K) when the quasi-RRHO enthalpy replaces the harmonic one (zero-point part of the damped modes included)
    for lab, mask in [("all tier A+", np.ones(len(M), bool)), ("0 rotatable bonds", (M.n_rot == 0).values), ("1 rotatable bond", (M.n_rot == 1).values), ("2 or more rotatable bonds", (M.n_rot >= 2).values),
                      ("with a mode at the floor", (M.n_floor_modes > 0).values), ("without", (M.n_floor_modes == 0).values)]:
        if mask.sum() < 3: continue
        inc_rows.append(dict(model=m, subset=lab, n=int(mask.sum()), mean_increment_ATcT=float(atct[mask].mean()), MSD=float(d[mask].mean()), RMSD=float(np.sqrt((d[mask] ** 2).mean())), MAD=float(np.abs(d[mask]).mean()),
                             max_abs=float(np.abs(d[mask]).max()), MSD_quasiRRHO=float((d + zq)[mask].mean()), RMSD_quasiRRHO=float(np.sqrt(((d + zq)[mask] ** 2).mean()))))
    if m == "uma-m": INC = M[["id", "name", "formula", "n_rot", "n_floor_modes", "lowest_cm", "thermal"]].assign(increment_ATcT=atct, difference=d)
IR = pd.DataFrame(inc_rows); IR.to_csv(EVAL / "protocol_enthalpy_increment_vs_atct.csv", index=False); INC.to_csv(EVAL / "protocol_enthalpy_increment_vs_atct_uma-m_per_molecule.csv", index=False)
print(IR[IR.model.isin(["uma-m", "aimnet2", "mace-off23-medium", "egret-1e", "xtb-gfn2"])].to_string(index=False))
print("\nUMA-m: largest differences"); print(INC.reindex(INC.difference.abs().sort_values(ascending=False).index).head(12).to_string(index=False))

# ---------------------------------------------------------------------------------------------------------------- 3. conformers in ATcT
print("\n=== 3. conformational contribution at 298.15 K from conformer-specific ATcT entries (equilibrium entry minus lowest conformer, kcal/mol)")
A_ = pd.read_csv(ROOT / "build" / "atct_tn1228_gas_HCNOF_closed_shell.csv"); crow = []
for key, g in A_.groupby("inchikey"):
    eq = g[g.equilibrium_entry]; conf = g[(~g.equilibrium_entry) & (~g.excited_state) & ~g.state.str.contains("singlet|triplet", case=False)]
    if len(eq) != 1 or len(conf) < 2: continue
    eq = eq.iloc[0]; low = conf[(conf.dHf0_kJ - eq.dHf0_kJ).abs() < 0.011]
    if len(low) == 0: continue
    low = low.sort_values("dHf298_kJ").iloc[0]; others = conf[conf.atct_id != low.atct_id]
    crow.append(dict(name=eq["name"], formula=eq.formula, atct_id=eq.atct_id, lowest_conformer=low.state, n_conformer_entries=len(conf), conformational_term_kcal=(eq.dHf298_kJ - low.dHf298_kJ) * KJ,
                     next_conformer_dH0_kcal=float((others.dHf0_kJ - eq.dHf0_kJ).min() * KJ) if len(others) else np.nan, unc_kcal=eq.unc_kJ * KJ))
CF = pd.DataFrame(crow); CF["id"] = CF.atct_id.map({v: k for k, v in B.atct_id.dropna().items()}); CF["n_rot"] = CF.id.map(B.n_rot)
CF = CF.sort_values("conformational_term_kcal", ascending=False); CF.to_csv(EVAL / "protocol_atct_conformer_terms.csv", index=False)
t = CF.conformational_term_kcal
print(f"species with an equilibrium entry and at least two conformer entries: {len(CF)} (in the benchmark: {int(CF.id.notna().sum())}); term: median {t.median():.2f}, mean {t.mean():.2f}, "
      f"90th percentile {t.quantile(0.9):.2f}, max {t.max():.2f}; above 0.25 kcal/mol: {int((t > 0.25).sum())}, above 0.5: {int((t > 0.5).sum())}")
print(CF.head(15)[["name", "formula", "lowest_conformer", "n_conformer_entries", "conformational_term_kcal", "next_conformer_dH0_kcal", "unc_kcal", "id", "n_rot"]].to_string(index=False))

# ---------------------------------------------------------------------------------------------------------------- 4. bond-separation route
print("\n=== 4. bond-separation (isodesmic, CBH-1) route with ATcT fragments")
FRAG = {("C", "C", 1): "CC", ("C", "C", 2): "C=C", ("C", "C", 3): "C#C", ("C", "N", 1): "CN", ("C", "N", 2): "C=N", ("C", "N", 3): "C#N", ("C", "O", 1): "CO", ("C", "O", 2): "C=O", ("C", "F", 1): "CF",
        ("N", "N", 1): "NN", ("N", "N", 2): "N=N", ("N", "O", 1): "NO", ("N", "O", 2): "N=O", ("F", "N", 1): "NF", ("O", "O", 1): "OO", ("F", "O", 1): "OF"}
HYD = {"C": "C", "N": "N", "O": "O", "F": "F"}
def flatkey(smi):
    mol = Chem.MolFromSmiles(smi); Chem.RemoveStereochemistry(mol); return Chem.MolToInchiKey(mol)
B["flatkey"] = [flatkey(s) for s in B.smiles]
def find(smi):
    """benchmark id of a fragment: tier A+ entry with this connectivity (lowest enthalpy if there are stereoisomers)"""
    c = B[(B.flatkey == flatkey(smi)) & (B.tier == "A+") & B.has_model_runs]
    return c.dHf_ref_kcal.idxmin() if len(c) else None
FID = {k: find(s) for k, s in FRAG.items()}; HID = {k: find(s) for k, s in HYD.items()}
print("fragments:", {FRAG[k]: (v, B.name[v] if v else None) for k, v in FID.items()}); print("hydrides:", {k: (v, B.name[v]) for k, v in HID.items()})
def counts(smi):
    m = Chem.AddHs(Chem.MolFromSmiles(smi)); return Counter(a.GetSymbol() for a in m.GetAtoms())
def reaction(smi):
    """molecule + sum (degree - 1) hydrides -> sum over heavy-atom bonds of the two-heavy-atom fragment with the same formal bond order"""
    mol = Chem.MolFromSmiles(smi)
    if mol is None or any(a.GetFormalCharge() != 0 or a.GetNumRadicalElectrons() for a in mol.GetAtoms()): return None, "formal charges"
    Chem.Kekulize(mol, clearAromaticFlags=True)
    if mol.GetNumBonds() < 2: return None, "fewer than two bonds between heavy atoms"
    prod, reac = Counter(), Counter()
    for b in mol.GetBonds():
        k = tuple(sorted([b.GetBeginAtom().GetSymbol(), b.GetEndAtom().GetSymbol()])) + (int(b.GetBondTypeAsDouble()),)
        if FID.get(k) is None: return None, f"no ATcT fragment for the bond {k}"
        prod[FID[k]] += 1
    for a in mol.GetAtoms():
        if a.GetDegree() > 1: reac[HID[a.GetSymbol()]] += a.GetDegree() - 1
    lhs = counts(smi); rhs = Counter()
    for i, n in reac.items():
        for el, c in counts(B.smiles[i]).items(): lhs[el] += n * c
    for i, n in prod.items():
        for el, c in counts(B.smiles[i]).items(): rhs[el] += n * c
    if lhs != rhs: return None, "not balanced"
    return (prod, reac), None
RX, why = {}, Counter()
for i in B.index[B.evaluate]:
    r, w = reaction(B.smiles[i])
    if r is None: why[w.split(" (")[0] if not w.startswith("no ATcT") else "no ATcT fragment for a bond type"] += 1
    else: RX[i] = r
print(f"molecules with a bond-separation reaction: {len(RX)} of {int(B.evaluate.sum())}; not treated: {dict(why)}")
bs_rows, BSW = [], pd.DataFrame(index=list(RX))
for m in SHOW:
    M = load_model(m).set_index("id"); Hm = M.E_model_kcal + M.H298_minus_E; ev = pd.read_csv(EVAL / f"{m}_evaluated.csv").set_index("id")
    out = {}
    for i, (prod, reac) in RX.items():
        need = [i] + list(prod) + list(reac)
        if any(j not in Hm.index or not np.isfinite(Hm[j]) for j in need): continue
        drH = sum(n * Hm[j] for j, n in prod.items()) - Hm[i] - sum(n * Hm[j] for j, n in reac.items())
        out[i] = sum(n * B.dHf_ref_kcal[j] for j, n in prod.items()) - sum(n * B.dHf_ref_kcal[j] for j, n in reac.items()) - drH - B.dHf_ref_kcal[i]
    e = pd.Series(out); BSW[m] = e; ids = e.index.intersection(ev.index)
    for lab, sel in [("all", ids), ("tier A+", [j for j in ids if B.tier[j] == "A+"]), ("tier A", [j for j in ids if B.tier[j] == "A"]), ("tier B", [j for j in ids if B.tier[j] == "B"]),
                     ("tier A+, 3-5 heavy atoms", [j for j in ids if B.tier[j] == "A+" and B.n_heavy[j] <= 5]), ("tier A+, 6 or more heavy atoms", [j for j in ids if B.tier[j] == "A+" and B.n_heavy[j] >= 6])]:
        if len(sel) < 4: continue
        a, b_, c = metrics(e[sel].values), metrics(ev.err_cv[sel].values), metrics(ev.err_raw[sel].values)
        lo, hi = boot_ci(e[sel].values, "u95", nboot=4000); dl = boot_diff(e[sel].values, ev.err_cv[sel].values, "u95", nboot=4000)
        bs_rows.append(dict(model=m, subset=lab, n=len(sel), u95_bond_sep=a["u95"], u95_bs_lo=lo, u95_bs_hi=hi, MAD_bond_sep=a["MAD"], MSD_bond_sep=a["MSD"], P95_bond_sep=a["P95"],
                            u95_atom_equiv=b_["u95"], MAD_atom_equiv=b_["MAD"], MSD_atom_equiv=b_["MSD"], u95_raw_atomisation=c["u95"], MAD_raw_atomisation=c["MAD"], MSD_raw_atomisation=c["MSD"],
                            du95_bs_minus_ae=dl[0], du95_lo=dl[1], du95_hi=dl[2], slope_bs_per_heavy_atom=float(np.polyfit(B.n_heavy[sel].values.astype(float), e[sel].values, 1)[0])))
BS = pd.DataFrame(bs_rows); BS.to_csv(EVAL / "bond_separation_summary.csv", index=False)
BSW.join(B[["name", "formula", "tier", "n_heavy", "dHf_ref_kcal"]]).to_csv(EVAL / "bond_separation_errors_per_molecule.csv")
cols = ["model", "subset", "n", "u95_bond_sep", "u95_bs_lo", "u95_bs_hi", "MAD_bond_sep", "MSD_bond_sep", "u95_atom_equiv", "MAD_atom_equiv", "MSD_atom_equiv", "u95_raw_atomisation", "MAD_raw_atomisation", "MSD_raw_atomisation", "du95_bs_minus_ae", "du95_lo", "du95_hi", "slope_bs_per_heavy_atom"]
print(BS[BS.subset.isin(["all", "tier A+", "tier A", "tier A+, 3-5 heavy atoms", "tier A+, 6 or more heavy atoms"])][cols].to_string(index=False))

# ---------------------------------------------------------------------------------------------------------------- 5. size drift
print("\n=== 5. drift of the signed error with the number of heavy atoms (kcal/mol per heavy atom; 95 % bootstrap interval)")
rng = np.random.default_rng(5); srow = []
for m in ["uma-m", "aimnet2", "mace-off23-medium", "ani-1ccx"]:
    ev = pd.read_csv(EVAL / f"{m}_evaluated.csv")
    for col, route in [("err_cv", "atom equivalents (cross-validated)"), ("err_raw", "raw atomisation")]:
        if col == "err_raw" and m in ("aimnet2", "ani-1ccx"): continue
        for lab, mask in [("all", np.ones(len(ev), bool)), ("tier A+", (ev.tier == "A+").values), ("tier A", (ev.tier == "A").values), ("tier B", (ev.tier == "B").values)]:
            x = ev.n_heavy.values[mask].astype(float); y = ev[col].values[mask]; s = np.polyfit(x, y, 1)[0]
            bs = [np.polyfit(x[j], y[j], 1)[0] for j in rng.integers(0, len(x), (2000, len(x)))]
            srow.append(dict(model=m, route=route, subset=lab, n=int(mask.sum()), slope=s, lo=np.percentile(bs, 2.5), hi=np.percentile(bs, 97.5), MSD=float(y.mean())))
SD = pd.DataFrame(srow); SD.to_csv(EVAL / "size_drift.csv", index=False); print(SD.round(3).to_string(index=False))
