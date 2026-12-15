#!/usr/bin/env python3
"""Tables of the paper and of the Supporting Information as CSV files with formatted cells (analysis/output/tables/).

Everything is read from the output tables of the analysis scripts; no number is typed here.  kcal/mol unless a header says otherwise;
u95 = 2 RMSD; MAD = mean absolute deviation; MSD = mean signed deviation (model minus reference); intervals are 95 % bootstrap intervals.
"""
import sys; from pathlib import Path as _P; sys.path.insert(0, str(_P(__file__).resolve().parent))
import numpy as np, pandas as pd
from core import *
TAB = OUT / "tables"; TAB.mkdir(exist_ok=True, parents=True)
B = benchmark().set_index("id"); H = pd.read_csv(EVAL / "headline.csv").set_index("model"); S = pd.read_csv(EVAL / "summary_long.csv")
M = "−"
f2 = lambda x, d=2: "–" if x is None or (isinstance(x, float) and not np.isfinite(x)) else f"{x:.{d}f}".replace("-", M)
sg = lambda x, d=2: "–" if not np.isfinite(x) else ("+" if x > 0 else M if x < 0 else "") + f"{abs(x):.{d}f}"
ci = lambda v, lo, hi, d=2: f"{f2(v, d)} [{f2(lo, d)}, {f2(hi, d)}]"
def out(name, rows, header): pd.DataFrame(rows, columns=header).to_csv(TAB / f"{name}.csv", index=False); print(f"{name}: {len(rows)} rows")
def srow(m, subset): r = S[(S.model == m) & (S.subset == subset)]; return r.iloc[0] if len(r) else None
ORDER = MODELS; ev = B[B.evaluate]
SH = {"pentafluoro(trifluoromethyl)benzene": "octafluorotoluene", "3,4-dihydroxy-3-cyclobutene-1,2-dione": "squaric acid", "2,4,6-cycloheptatriene-1-one": "tropone", "propyleneimine": "2-methylaziridine",
      "bishydroxymethylperoxide": "bis(hydroxymethyl) peroxide", "hexafluoropropylene": "hexafluoropropene", "pentaerythritoltetranitrate": "pentaerythritol tetranitrate"}

# ---------------------------------------------------------------- Table 1: composition
ne = lambda mask: int((B.evaluate & mask).sum()); xr = B.exclude_reason.fillna(""); cc = B.curation_category.fillna("")
dip = B.charge_class.fillna("").str.startswith("standard dipolar group")
hc = (B.n_N == 0) & (B.n_O == 0) & (B.n_F == 0); cho = (B.n_O > 0) & (B.n_N == 0) & (B.n_F == 0)
n_el, n_mf, n_x, n_nr = int(xr.str.startswith("elemental").sum()), int(xr.str.startswith("multi-fragment").sum()), int(xr.str.startswith("discordant").sum()), int(xr.str.startswith("ATcT value available").sum())
n_sa = int(cc.isin(["structure-value mismatch", "ambiguous structure"]).sum()); n_ev = int((cc.str.startswith("i:") & (B.curation_action == "exclude")).sum())
t1 = [("Molecules of the compilation in scope", str(len(B)), "closed-shell, neutral, H/C/N/O/F only, one entry per structure"),
      ("Evaluation set (benchmark version 1.2)", str(int(B.evaluate.sum())), ""),
      ("  at most 9 / at least 10 heavy atoms", f"{ne(B.n_heavy <= 9)} / {ne(B.n_heavy >= 10)}", f"largest molecule: {int(ev.n_heavy.max())} heavy atoms"),
      ("  ATcT tier (A+)", str(ne(B.tier == 'A+')), "ATcT TN 1.228 value, assigned by structure"),
      ("  tier A", str(ne(B.tier == 'A')), "at least two compiled values, concordant within 1 kcal/mol"),
      ("  tier B", str(ne(B.tier == 'B')), f"one compiled value ({ne((B.tier == 'B') & (B.n_values == 1))}) or concordant within 2 kcal/mol ({ne((B.tier == 'B') & (B.n_values > 1))})"),
      ("  tier C", str(ne(B.tier == 'C')), "compiled values spread over more than 2 kcal/mol"),
      ("  hydrocarbons / C, H, O only / with N / with F", f"{ne(hc)} / {ne(cho)} / {ne(B.n_N > 0)} / {ne(B.n_F > 0)}", ""),
      ("  charge-separated group", str(ne(dip)), "nitro, N-oxide, azide, diazo, isocyanide"),
      ("  stereochemistry assigned by enumeration", str(ne(B.stereo_assumed.astype(bool))), "lowest MMFF94 diastereomer"),
      ("  in QM9 / among the SPICE 1.x input molecules", f"{ne(B.in_qm9.astype(bool))} / {ne(B.in_spice_v1_inputs.astype(bool))}", "identical InChIKey connectivity layer"),
      ("  compiled value replaced on independent evidence", str(ne(B.curation_action == 'replace')), "Section 3.4"),
      ("Not evaluated", str(int((~B.evaluate).sum())), f"{n_el} elemental reference states, {n_mf} multi-fragment entry, {n_x} discordant without a majority, {n_nr} without model runs, {n_sa} structure–value mismatches or ambiguous structures, {n_ev} excluded on independent or documentary evidence")]
out("table1_composition", t1, ["Item", "n", "Note"])

# ---------------------------------------------------------------- Table 2: accuracy
HAS_ATOMS = {"uma-m", "uma-s", "mace-off23-medium", "mace-off23-small", "egret-1", "egret-1e"}
t2 = []
for m in ORDER:
    r = H.loc[LABEL[m]]
    t2.append((LABEL[m], str(int(r.n)), ci(r.u95, r.u95_lo, r.u95_hi), f2(r.P95), f2(r.MAD), sg(r.MSD), str(int(r.n_Aplus)), ci(r.u95_Aplus, r.u95_Aplus_lo, r.u95_Aplus_hi), f2(r.MAD_Aplus), sg(r.MSD_Aplus),
               (ci(r.raw_u95_Aplus, r.raw_u95_Aplus_lo, r.raw_u95_Aplus_hi) if m in HAS_ATOMS else "–"), f2(r.GPU_h, 1)))
out("table2_accuracy", t2, ["Method", "n", "u95 [95 % interval]", "P95", "MAD", "MSD", "n (ATcT)", "u95, ATcT tier [95 % interval]", "MAD, ATcT tier", "MSD, ATcT tier", "u95, ATcT tier, no fitted parameter", "GPU h"])

# ---------------------------------------------------------------- Table 3: the potential and its functional
D2 = pd.read_csv(EVAL / "dft_enthalpy_summary.csv"); t3 = []
names = [("wB97M-V/def2-TZVPD, raw atomisation", "ωB97M-V/def2-TZVPD", "atomisation, no fitted parameter"), ("wB97M-V/def2-TZVPD, raw atomisation + atomic spin-orbit", "ωB97M-V/def2-TZVPD", "atomisation + atomic spin–orbit terms"),
         ("wB97M-V/def2-TZVPD, atom equivalents", "ωB97M-V/def2-TZVPD", "atom equivalents"), ("UMA-m 1.1, raw atomisation", "UMA-m 1.1", "atomisation, no fitted parameter"),
         ("UMA-m 1.1, raw atomisation + atomic spin-orbit", "UMA-m 1.1", "atomisation + atomic spin–orbit terms"), ("UMA-m 1.1, atom equivalents", "UMA-m 1.1", "atom equivalents"),
         ("AIMNet2, atom equivalents", "AIMNet2", "atom equivalents"), ("MACE-OFF23 medium, atom equivalents", "MACE-OFF23 medium", "atom equivalents"), ("Egret-1, atom equivalents", "Egret-1", "atom equivalents"),
         ("ANI-1ccx, atom equivalents", "ANI-1ccx", "atom equivalents"), ("GFN2-xTB, atom equivalents", "GFN2-xTB", "atom equivalents")]
for key, meth, route in names:
    a = D2[(D2.subset == "tier A+") & (D2.route == key)].iloc[0]; b = D2[(D2.subset == "tier A") & (D2.route == key)].iloc[0]
    t3.append((meth, route, str(int(a.n)), ci(a.u95, a.u95_lo, a.u95_hi), f2(a.MAD), sg(a.MSD), str(int(b.n)), ci(b.u95, b.u95_lo, b.u95_hi), f2(b.MAD), sg(b.MSD)))
out("table3_functional", t3, ["Energies from", "Route", "n (ATcT)", "u95, ATcT tier [95 % interval]", "MAD", "MSD", "n (tier A)", "u95, tier A [95 % interval]", "MAD", "MSD"])

# ---------------------------------------------------------------- Table 4: provenance
groups = ["provenance: ATcT TN 1.228 (tier A+)", "provenance: several values, tier A", "provenance: several values, tier B or C", "provenance: single value: Yaws handbook", "provenance: single value: Pedley",
          "provenance: single value: NIST WebBook", "provenance: single value: additional literature", "provenance: single value: Cox–Pilcher", "provenance: single value: Cioslowski set", "provenance: single value: other sources",
          "provenance: replaced value (independent measurement)"]
pm = ["uma-m", "aimnet2", "mace-off23-medium", "ani-1ccx"]; t4 = []
for g in groups:
    r0 = srow("uma-m", g); row = [g.replace("provenance: ", "").replace("single value: ", "one value: ").replace(" (tier A+)", ""), str(int(r0.n))]
    for m in pm:
        r = srow(m, g); row.append("–" if r is None or r.n < 5 else f"{f2(r.u95)} / {f2(r.MAD)}" + (f" (n = {int(r.n)})" if int(r.n) != int(r0.n) else ""))
    t4.append(tuple(row))
out("table4_provenance", t4, ["Provenance of the reference value", "n"] + [f"{LABEL[m]}: u95 / MAD" for m in pm])

# ---------------------------------------------------------------- Table 5: the forty largest contradictions by evidence category
F = pd.read_csv(EVAL / "forty_largest_contradictions.csv", index_col=0)
def names_of(mask, k=4): n = [SH.get(x, x) for x in F[mask].name.tolist()]; return ", ".join(n[:k]) + (f" and {len(n) - k} more" if len(n) > k else "")
c = F.curation_category.fillna(""); a = F.curation_action.fillna("")
t5 = [("i", "an independent measurement or high-level calculation contradicts the compiled value", str(int((c.str.startswith("i:") & (a == "replace")).sum())), "reference replaced", names_of(c.str.startswith("i:") & (a == "replace"))),
      ("i", "the compiled value belongs to another species, is not a measurement, or is contradicted by reaction calorimetry", str(int((c.str.startswith("i:") & (a == "exclude")).sum())), "entry excluded", names_of(c.str.startswith("i:") & (a == "exclude"))),
      ("confirmed", "independent measurements agree with the compiled value", str(int(c.str.startswith("confirmed").sum())), "kept; the models are in error", names_of(c.str.startswith("confirmed"))),
      ("ii", "group additivity only", str(int(c.str.startswith("ii:").sum())), "kept, flagged", names_of(c.str.startswith("ii:"))),
      ("iii", "unresolved: no independent value, or the only measurement is the source of the compiled value", str(int(c.str.startswith("iii:").sum())), "kept, flagged", names_of(c.str.startswith("iii:")))]
out("table5_evidence", t5, ["Category", "Evidence", "n", "Action", "Molecules"])

# ---------------------------------------------------------------- Table 6: vibrational consistency and decomposition
Z = pd.read_csv(EVAL / "zpve_consistency.csv").set_index("model"); HY = pd.read_csv(EVAL / "hybrid_energy_vibration_check.csv"); t6 = []
for m in ORDER:
    z = Z.loc[LABEL[m]]; own = H.loc[LABEL[m]]; hy = HY[(HY.electronic_energy == LABEL[m]) & (HY.vibrational_terms == "UMA-m 1.1")]
    t6.append((LABEL[m], f2(z.median_ratio, 3), f2(z.pct_gt2, 1), f2(z.pct_gt5, 1), f2(z.pct_gt10, 1), f"{f2(own.u95)} / {f2(own.MAD)}", (f"{f2(hy.u95.iloc[0])} / {f2(hy.MAD.iloc[0])}" if len(hy) else "–")))
out("table6_vibrations", t6, ["Method", "median ZPVE ratio", "% beyond 2 %", "% beyond 5 %", "% beyond 10 %", "u95 / MAD, own vibrational terms", "u95 / MAD, UMA-m vibrational terms"])

# ================================================================ Supporting Information
fl = pd.read_csv(EVAL / "flow_of_entries.csv"); out("tableS1_flow", [(r.step, str(int(r.n))) for r in fl.itertuples()], ["Step", "n"])
ex = B[~B.evaluate].copy()
out("tableS2_not_evaluated", [(i, r["name"], r.formula, r.smiles, f2(r.dHf_compilation_kcal), r.exclude_reason, (r.curation_source if isinstance(r.curation_source, str) and r.curation_source != "this work" else "")) for i, r in ex.iterrows()],
    ["ID", "Name in the compilation", "Formula", "SMILES", "Compiled value", "Reason", "Source"])
AE = pd.read_csv(EVAL / "atom_equivalents.csv").set_index("model")
out("tableS3_atom_equivalents", [(LABEL[m],) + tuple(f"{sg(AE.loc[m, e])} ± {f2(AE.loc[m, e + '_fold_sd'])}" for e in "HCNOF") for m in ORDER], ["Method", "H", "C", "N", "O", "F"])
P = pd.read_csv(EVAL / "paired_comparisons.csv")
out("tableS4_paired", [(LABEL[r.model_a], LABEL[r.model_b], str(int(r.n)), ci(r.dMAD, r.dMAD_lo, r.dMAD_hi), f"[{f2(r.dMAD_family_lo)}, {f2(r.dMAD_family_hi)}]", ci(r.du95, r.du95_lo, r.du95_hi), f"[{f2(r.du95_family_lo)}, {f2(r.du95_family_hi)}]", f2(r.pearson_r), f2(r.covariance))
                       for r in P.itertuples()], ["Method a", "Method b", "n", "MAD(a) − MAD(b) [molecule-level interval]", "family-level interval", "u95(a) − u95(b) [molecule-level interval]", "family-level interval", "Pearson r of the errors", "covariance"])
FS = pd.read_csv(EVAL / "fold_stability.csv")
out("tableS5_folds", [(LABEL[r.model], f"{f2(r.MAD_mean)} ± {f2(r.MAD_sd)}", f"{f2(r.MAD_min)}–{f2(r.MAD_max)}", f"{f2(2 * r.RMSD_mean)} ± {f2(2 * r.RMSD_sd)}", f"{f2(2 * r.RMSD_min)}–{f2(2 * r.RMSD_max)}") for r in FS.itertuples()],
    ["Method", "MAD, mean ± SD over ten folds", "range", "u95, mean ± SD over ten folds", "range"])
keep = [s for s in S[S.model == "uma-m"].subset if not s.startswith(("raw atomisation route (no fitted parameter),", "protocol of the original", "provenance", "reference variant", "curated set", "all, leave"))]
SUBM = ["uma-m", "aimnet2", "mace-off23-medium", "egret-1e", "ani-1ccx", "ani-2x", "xtb-gfn2"]; rows = []
for s in keep:
    r0 = srow("uma-m", s); row = [s.replace("tier A+", "ATcT tier").replace("tiers A+ and A", "ATcT tier and tier A"), str(int(r0.n))]
    for m in SUBM:
        r = srow(m, s); no_atoms = s.startswith("raw atomisation") and m in ("aimnet2", "ani-1ccx", "ani-2x", "xtb-gfn2")       # no usable energies of isolated atoms
        row.append("–" if r is None or r.n < 5 or no_atoms else f"{f2(r.u95)} / {f2(r.MAD)} / {sg(r.MSD)}")
    rows.append(tuple(row))
out("tableS6_subsets", rows, ["Subset", "n (UMA-m)"] + [f"{LABEL[m]}" for m in SUBM])
rv = []
for m in ["uma-m", "aimnet2", "mace-off23-medium", "ani-1ccx"]:
    for s, lab in [("reference variant: compilation as it stands", "compilation as it stands"), ("reference variant: compilation + ATcT replacement", "ATcT values where available"), ("reference variant: curated (headline)", "curated (this work)")]:
        r = srow(m, s); rv.append((LABEL[m], lab, str(int(r.n)), ci(r.u95, r.u95_lo, r.u95_hi), f2(r.P95), f2(r.MAD), sg(r.MSD)))
out("tableS7_reference_variants", rv, ["Method", "Reference values", "n", "u95 [95 % interval]", "P95", "MAD", "MSD"])
R1 = pd.read_csv(EVAL / "atct_minus_compilation_residuals.csv")
out("tableS8_atct_minus_compilation", [(r.reference, r.subset, str(int(r.n)), sg(r.mean_delta), f2(r.RMS_delta), f2(r.RMS_heldout_residual), f2(r.MAD_residual), f2(r.P95_residual), str(int(r.n_gt1)), str(int(r.n_gt2)), f2(r.max_abs)) for r in R1.itertuples()],
    ["Compilation consensus", "Subset", "n", "mean difference", "RMS difference", "RMS residual, held out", "MAD of the residual", "P95", "beyond 1", "beyond 2", "largest"])
EO = pd.read_csv(EVAL / "atct_minus_compilation_element_offsets.csv")
out("tableS9_element_offsets", [(r.reference, str(int(r.n))) + tuple(ci(getattr(r, e), getattr(r, e + "_lo"), getattr(r, e + "_hi")) for e in "HCNOF") for r in EO.itertuples()], ["Compilation consensus", "n", "H", "C", "N", "O", "F"])
FV = pd.read_csv(EVAL / "atom_equivalent_fit_variants_metrics.csv"); FC = pd.read_csv(EVAL / "atom_equivalent_fit_variants_coefficients.csv"); CL = pd.read_csv(EVAL / "contradiction_list_stability.csv").set_index("fit")
rows = []
for fit in FV.fit.unique():
    d = FV[(FV.fit == fit) & (FV.model == "UMA-m 1.1")].set_index("subset"); c_ = FC[(FC.fit == fit) & (FC.model == "UMA-m 1.1")].iloc[0]; k = CL.loc[fit]
    rows.append((fit.replace(" (as submitted)", "").replace("tiers A+ and A", "ATcT tier and tier A").replace("tier A+", "ATcT tier"), str(int(c_.n_fit)), ", ".join(sg(c_[e]) for e in "HCNOF"), f"{f2(d.loc['all', 'u95'])} / {f2(d.loc['all', 'MAD'])}",
                 f"{f2(d.loc['tier A+', 'u95'])} / {f2(d.loc['tier A+', 'MAD'])} / {sg(d.loc['tier A+', 'MSD'])}", str(int(k.n)), str(int(k.common_with_submitted)), str(int(k.sign_changes))))
out("tableS10_fit_variants", rows, ["Fit of the atom equivalents", "molecules in the fit", "H, C, N, O, F", "all: u95 / MAD", "ATcT tier: u95 / MAD / MSD", "contradicted values", "in common with the least-squares fit on all tiers", "sign changes"])
SE = pd.read_csv(EVAL / "shared_error_by_tier.csv")
out("tableS11_shared_error", [(r.models.replace("ωB97M-trained lineages (", "").replace("the same three and ANI-1ccx (fluorine-free molecules)", "the same three and ANI-1ccx, fluorine-free molecules").rstrip(")"), r.tier.replace("A+", "ATcT"),
                               ("none" if r.matching == "none" else "matched to the ATcT tier"), str(int(r.n)), ci(r.sd_shared, r.sd_shared_lo, r.sd_shared_hi), ci(r.sd_specific, r.sd_specific_lo, r.sd_specific_hi), f2(r.mean_covariance), f2(r.mean_pearson))
                              for r in SE.itertuples()], ["Potentials", "Tier", "Matching", "n", "SD of the shared error [95 % interval]", "SD of the potential-specific error [95 % interval]", "mean covariance", "mean Pearson r"])
V = pd.read_csv(EVAL / "protocol_rrho_variants.csv"); rows = []
for m in ["uma-m", "aimnet2", "mace-off23-medium", "egret-1e", "xtb-gfn2"]:
    for r in V[V.model == m].itertuples():
        g = lambda k: getattr(r, k, np.nan)
        rows.append((LABEL[m], r.variant, str(int(r.n)), f2(r.u95), f2(r.MAD), f2(g("u95_Aplus")), f2(g("MAD_Aplus")), sg(g("mean_shift")), sg(g("mean_shift_rot5plus")), f2(g("rms_change_of_cv_error"))))
out("tableS12_rrho_variants", rows, ["Method", "Variant", "n", "u95", "MAD", "u95, ATcT tier", "MAD, ATcT tier", "mean shift", "mean shift, five or more rotatable bonds", "RMS change of the cross-validated error"])
IR = pd.read_csv(EVAL / "protocol_enthalpy_increment_vs_atct.csv")
out("tableS13_increments", [(LABEL[r.model], r.subset.replace("all tier A+", "all"), str(int(r.n)), sg(r.MSD), f2(r.RMSD), f2(r.max_abs), sg(r.MSD_quasiRRHO), f2(r.RMSD_quasiRRHO)) for r in IR.itertuples()],
    ["Method", "Molecules of the ATcT tier", "n", "MSD, harmonic", "RMSD, harmonic", "largest", "MSD, quasi-RRHO", "RMSD, quasi-RRHO"])
CF = pd.read_csv(EVAL / "protocol_atct_conformer_terms.csv")
out("tableS14_conformers", [(r.name, r.formula, r.lowest_conformer.replace("g, ", ""), str(int(r.n_conformer_entries)), f2(r.conformational_term_kcal), f2(r.next_conformer_dH0_kcal), f2(r.unc_kcal), (r.id if isinstance(r.id, str) else "–")) for r in CF.itertuples()],
    ["Species (ATcT TN 1.228)", "Formula", "Lowest conformer", "conformer entries", "equilibrium entry minus lowest conformer, 298.15 K", "next conformer at 0 K", "ATcT uncertainty", "ID in the benchmark"])
BS = pd.read_csv(EVAL / "bond_separation_summary.csv")
out("tableS15_bond_separation", [(LABEL[r.model], r.subset.replace("tier A+", "ATcT tier"), str(int(r.n)), ci(r.u95_bond_sep, r.u95_bs_lo, r.u95_bs_hi), f2(r.MAD_bond_sep), sg(r.MSD_bond_sep), f"{f2(r.u95_atom_equiv)} / {f2(r.MAD_atom_equiv)}",
                                  (f"{f2(r.u95_raw_atomisation)} / {f2(r.MAD_raw_atomisation)}" if r.model in HAS_ATOMS else "–"), ci(r.du95_bs_minus_ae, r.du95_lo, r.du95_hi)) for r in BS.itertuples()],
    ["Method", "Subset", "n", "bond separation: u95 [95 % interval]", "MAD", "MSD", "atom equivalents: u95 / MAD", "raw atomisation: u95 / MAD", "u95, bond separation minus atom equivalents"])
TM = pd.read_csv(EVAL / "training_membership_tests.csv"); TX = pd.read_csv(EVAL / "training_membership_relative_to_xtb.csv"); rows = []
for mem in TM.membership.unique():
    for m in ORDER:
        d = TM[(TM.membership == mem) & (TM.model == m)].set_index("comparison"); x = TX[(TX.membership == mem) & (TX.model == LABEL[m])]
        g = lambda k: ci(d.loc[k, "MAD_members_minus_nonmembers"], d.loc[k, "lo"], d.loc[k, "hi"])
        rows.append((mem, LABEL[m], str(int(d.loc["unadjusted", "n_members"])), g("unadjusted"), g("<= 9 heavy atoms, tiers A+ and A"), g("stratified by size, composition and tier"),
                     (ci(x.relative_contrast_minus_xtb.iloc[0], x.lo.iloc[0], x.hi.iloc[0]) if len(x) else "control")))
out("tableS16_membership", rows, ["Membership", "Method", "members", "unadjusted", "at most 9 heavy atoms, ATcT tier and tier A", "stratified by size, composition and tier", "stratified, relative to GFN2-xTB (fractions of the MAD)"])
E1 = pd.read_csv(EVAL / "dft_vs_uma_energy_summary.csv")
out("tableS17_dft_energy", [(r.subset.replace("tier A+", "ATcT tier"), str(int(r.n)), sg(r.total_energy_MSD), f2(r.total_energy_RMSD), sg(r.TAEe_MSD), f2(r.TAEe_RMSD), f2(r.TAEe_max_abs), f2(r.TAEe_per_atom_RMSD, 3), f2(r.after_element_offsets_RMSD), f2(r.after_element_offsets_max_abs)) for r in E1.itertuples()],
    ["Subset", "n", "total energy: MSD", "RMSD", "atomisation energy: MSD", "RMSD", "largest", "RMSD per atom", "after element offsets: RMSD", "largest"])
out("tableS18_dft_routes", [(r.subset.replace("tier A+", "ATcT tier"), r.route.replace("wB97M-V", "ωB97M-V"), str(int(r.n)), ci(r.u95, r.u95_lo, r.u95_hi), f2(r.P95), f2(r.MAD), sg(r.MSD), f2(r.MaxAD)) for r in D2.itertuples()],
    ["Subset", "Method and route", "n", "u95 [95 % interval]", "P95", "MAD", "MSD", "largest"])
FP = pd.read_csv(EVAL / "dft_full_protocol_summary.csv")
out("tableS19_dft_full", [(r.route.replace("wB97M-V", "ωB97M-V"), str(int(r.n)), ci(r.u95, r.u95_lo, r.u95_hi), f2(r.MAD), sg(r.MSD), f2(r.MaxAD)) for r in FP.itertuples()], ["Route", "n", "u95 [95 % interval]", "MAD", "MSD", "largest"])
EN = pd.read_csv(EVAL / "ensembles_fluorine_free.csv")
out("tableS20_averages", [(r.predictor, str(int(r.n)), ci(r.u95, r.u95_lo, r.u95_hi), f2(r.MAD), sg(r.MSD), f2(r.u95_Aplus), f2(r.MAD_Aplus)) for r in EN.itertuples()], ["Predictor", "n", "u95 [95 % interval]", "MAD", "MSD", "u95, ATcT tier", "MAD, ATcT tier"])
CC = pd.read_csv(EVAL / "contradicted_reference_values.csv", index_col=0)
out("tableS21_contradicted", [(i, SH.get(r["name"], r["name"]), r.formula, r.tier.replace("A+", "ATcT"), str(int(r.n_values)), r.sources.replace(";", "; "), f2(r.dHf_ref_kcal), sg(r.wB97M_lineages_median), (sg(r["ani-1ccx"]) if np.isfinite(r["ani-1ccx"]) else "–"),
                               (sg(r["ani-2x"]) if np.isfinite(r["ani-2x"]) else "–"), r.evidence) for i, r in CC.iterrows()],
    ["ID", "Name", "Formula", "Tier", "values", "Sources", "Reference value", "ωB97M-trained potentials (median)", "ANI-1ccx", "ANI-2x", "Evidence"])
out("tableS22_forty", [(str(int(r["rank"])), i, SH.get(r["name"], r["name"]), r.formula, r.sources.replace(";", "; "), f2(r.dHf_compilation_kcal), sg(r.wB97M_lineages_median), (sg(r["ani-1ccx"]) if np.isfinite(r["ani-1ccx"]) else "–"), (sg(r["ani-2x"]) if np.isfinite(r["ani-2x"]) else "–"),
                        r.curation_category, r.curation_action, r.curation_basis, (r.curation_source if r.curation_source != "this work" else "")) for i, r in F.iterrows()],
    ["Rank", "ID", "Molecule", "Formula", "Source of the compiled value", "Compiled value", "ωB97M-trained potentials (median) minus compiled value", "ANI-1ccx", "ANI-2x", "Evidence category", "Action", "Basis", "Source"])
