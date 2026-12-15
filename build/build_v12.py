#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Benchmark v1.2: auditable provenance for every reference value.

    python build_v12.py structures_v1.csv Measured_Enthalpy_V2.7.xlsx atct_tn1228_gas_HCNOF_closed_shell.csv atct_tn1228_all_species.csv \
                        reference_curation.csv ../hf298_benchmark.csv

Inputs
  structures_v1.csv      ids, names, SMILES (as compiled and with assigned stereochemistry), InChIKeys, descriptors and training-set flags of
                         the 1589 closed-shell H/C/N/O/F molecules (output of build_benchmark.py; ids are those of all model runs)
  Measured_Enthalpy_V2.7.xlsx   Bains et al., Zenodo 10.5281/zenodo.4661783, sheet "Measured Enthalpy": 24 value columns (kJ/mol) from 12 named sources
  atct_tn1228_*.csv      output of parse_atct_page.py for the saved ATcT page (Thermochemical Network 1.228, 26 July 2026)
  reference_curation.csv every individually examined entry with the action taken (replace / exclude / keep), its evidence category
                         (i independent measurement or documentary evidence, ii additivity only, iii unresolved, confirmed) and the source

What is recorded for every molecule
  * the row of the Bains spreadsheet, the name and SMILES written there, and EVERY value with the column it comes from;
  * the compilation consensus (median of all values), the full and the robust spread, the number of values and of distinct sources;
  * the ATcT species assigned BY STRUCTURE (identical standard InChIKey and identical fixed-H InChIKey, computed with RDKit from the
    SMILES published by ATcT), its ATcT ID, state label, value, 95 % uncertainty and network version;
  * the reference value actually used, its kind (ATcT / replaced with citation / compilation median), the provenance tier, the phase
    (gas), charge (0) and multiplicity (1).

Tiers   A+  ATcT TN 1.228 value          A  >= 2 values, robust spread <= 1 kcal/mol          B  one value, or robust spread <= 2 kcal/mol
        C   robust spread > 2 kcal/mol   X  discordant values without a majority (not evaluated)
The spread-based quantity unc_proxy_kcal is the FULL robust spread (it encloses all concordant values); it is a measure of concordance
between tabulations, not a 95 % uncertainty, because the compilation carries no uncertainties and its sources are not independent.
"""
import sys, re
import numpy as np, pandas as pd
from rdkit import Chem, RDLogger
from rdkit.Chem import inchi
RDLogger.DisableLog("rdApp.*")
KJ = 1 / 4.184
COLS = ['Add Lit 1', 'Add Lit 2', 'Add Lit 3', 'Add Lit 4', 'Add Lit 5', 'Pedley', 'Cox-1', 'Cox-2', 'Cox-3', 'Cox-4', 'Cox-5', 'Winget', 'Stewart',
        'Jorgensen', 'ATcT', 'Sandler', 'Cioslowski', 'Yaws', 'NIST-1', 'NIST-2', 'NIST-3', 'NIST-4', 'NIST-5', 'JANAF']
SOURCE = {"Add Lit": "additional literature", "Pedley": "Pedley", "Cox": "Cox–Pilcher", "Winget": "Winget–Clark set", "Stewart": "Stewart set",
          "Jorgensen": "Jorgensen set", "ATcT": "ATcT (as compiled)", "Sandler": "JPL evaluation (Sander)", "Cioslowski": "Cioslowski set",
          "Yaws": "Yaws handbook", "NIST": "NIST WebBook", "JANAF": "JANAF"}
KIND = {"Pedley": "evaluated compilation of measurements", "Cox–Pilcher": "evaluated compilation of measurements", "JANAF": "evaluated compilation of measurements",
        "JPL evaluation (Sander)": "evaluated compilation of measurements", "ATcT (as compiled)": "thermochemical network (version not stated by the compilation)",
        "NIST WebBook": "database; measurements, and semi-empirical estimates where no measurement is listed",
        "Cioslowski set": "secondary reference set of a method-development paper", "Stewart set": "secondary reference set of a method-development paper",
        "Winget–Clark set": "secondary reference set of a method-development paper", "Jorgensen set": "secondary reference set of a method-development paper",
        "Yaws handbook": "handbook; measured and estimated values are not distinguished", "additional literature": "individual papers; includes computed values"}
src_of = lambda col: SOURCE[re.sub(r"[ \-]\d+$", "", col)]
MANUAL_ATCT = {   # assignments that the SMILES comparison cannot make; both were checked by hand
    "B0184": ("10544-73-7*0", "manual: the ATcT SMILES of N2O3 is not machine-readable; assigned by name (nitrogen sesquioxide) and formula"),
    "B0075": ("13776-62-0*1", "manual: the compilation SMILES is the trans isomer; the ATcT SMILES carries no E/Z descriptor, its state label does"),
}

def fixedh(smi, flat=False):
    m = Chem.MolFromSmiles(smi)
    if m is None: return None
    if flat: m = Chem.MolFromSmiles(Chem.MolToSmiles(m, isomericSmiles=False))
    s = Chem.MolToInchi(m, options="/FixedH"); return Chem.InchiToInchiKey(s) if s else None

def compilation_stats(vals):
    """vals: list of (column, kJ/mol).  Median consensus, spreads, tier — the rules of benchmark v1.0/v1.1."""
    v = np.array([x for _, x in vals], float); med = float(np.median(v))
    spread = float(v.max() - v.min()) * KJ if len(v) > 1 else np.nan
    keep = np.abs(v - med) * KJ <= 2 if len(v) >= 3 else np.ones(len(v), bool); vin = v[keep]
    rob = float(vin.max() - vin.min()) * KJ if len(vin) > 1 else np.nan
    if len(v) > 1 and spread > 12 and len(vin) < 3: tier = "X"
    elif len(vin) > 1 and rob <= 1: tier = "A"
    elif len(v) == 1 or (len(vin) > 1 and rob <= 2): tier = "B"
    else: tier = "C"
    return dict(dHf_compilation_kJ=med, dHf_compilation_kcal=med * KJ, spread_kcal=spread, spread_robust_kcal=rob, unc_proxy_kcal=rob, n_values=len(v), n_values_concordant=int(keep.sum()),
                outlier_columns=";".join(c for (c, _), k in zip(vals, keep) if not k), tier_compilation=tier)

def assign_atct(S, cand, allsp):
    G = cand[~cand.excited_state].copy()
    def representative(d):
        g = d[d.equilibrium_entry]
        if len(g): return g.iloc[0], "equilibrium entry of the species (state label g)"
        r = d.sort_values("dHf298_kJ").iloc[0]
        return r, f"state-specific entry ({r.state})" + ("" if len(d) == 1 else f"; lowest of {len(d)} entries of this structure")
    reps = {k: representative(d) for k, d in G.groupby("inchikey_fixedH")}
    G["key_flat"] = G.smiles_atct.map(lambda s: fixedh(s, flat=True)); flat = {}
    for k, d in G.groupby("key_flat"):
        if d.inchikey_fixedH.nunique() == 1: flat[k] = d.inchikey_fixedH.iloc[0]
    out = []
    for _, b in S.iterrows():
        keys = [fixedh(b.smiles), fixedh(b.smiles_original)]; hit = rule = None
        for k in keys:
            if k in reps: hit, how = reps[k]; rule = "identical structure (standard and fixed-H InChIKey); " + how; break
        if hit is None:
            kf = fixedh(b.smiles, flat=True)
            if kf in flat: hit, how = reps[flat[kf]]; rule = "identical constitution, stereo descriptor absent on one side; " + how
        if b.id in MANUAL_ATCT:
            aid, why = MANUAL_ATCT[b.id]; hit = allsp[allsp.atct_id == aid].iloc[0]; rule = why
        if hit is None: out.append(dict(id=b.id)); continue
        if b.id not in MANUAL_ATCT: assert hit["inchikey"][:14] == b.inchikey[:14], (b.id, hit["name"])        # same connectivity layer
        out.append(dict(id=b.id, atct_species=hit["name"], atct_formula=hit["formula"], atct_state=hit["state"], atct_id=hit["atct_id"],
                        atct_species_number=int(hit["species_number"]) if pd.notna(hit["species_number"]) else np.nan, atct_smiles=hit["smiles_atct"],
                        atct_dHf298_kJ=float(hit["dHf298_kJ"]), atct_unc_kJ=float(hit["unc_kJ"]) if pd.notna(hit["unc_kJ"]) else 0.0,
                        atct_dHf0_kJ=float(hit["dHf0_kJ"]) if pd.notna(hit["dHf0_kJ"]) else np.nan, atct_assignment=rule, atct_version=f"TN {hit['tn_version']}"))
    return pd.DataFrame(out)

def main(structures, xlsx, atct_cand, atct_all, curation, out):
    S = pd.read_csv(structures)
    X = pd.read_excel(xlsx, header=2); X.columns = [str(c).strip() for c in X.columns]; X["bains_row"] = np.arange(len(X)) + 4
    for c in COLS: X[c] = pd.to_numeric(X[c], errors="coerce")
    def ik(s):
        m = Chem.MolFromSmiles(str(s)); return inchi.MolToInchiKey(m) if m is not None else None
    X["inchikey"] = X.SMILES.map(ik); X = X[X.inchikey.isin(S.inchikey)]
    rows = []
    for key, d in X.groupby("inchikey"):
        vals = [(c, float(r[c])) for _, r in d.iterrows() for c in COLS if pd.notna(r[c])]
        srcs = list(dict.fromkeys(src_of(c) for c, _ in vals))
        rows.append(dict(inchikey=key, bains_row=";".join(str(int(x)) for x in d.bains_row), bains_name=" | ".join(str(x).strip() for x in d.Name), bains_smiles=" | ".join(str(x) for x in d.SMILES),
                         bains_values_kJ=";".join(f"{c}={x:g}" for c, x in vals), value_columns=";".join(c for c, _ in vals), sources=";".join(srcs), n_sources=len(srcs),
                         compilation_ATcT_kJ=next((x for c, x in vals if c == "ATcT"), np.nan), **compilation_stats(vals)))
    P = pd.DataFrame(rows)
    B = S.merge(P, on="inchikey", how="left", validate="one_to_one")
    assert B.dHf_compilation_kJ.notna().all()
    A = assign_atct(B, pd.read_csv(atct_cand), pd.read_csv(atct_all)); B = B.merge(A, on="id", how="left")
    has_atct = B.atct_id.notna()
    B["atct_dHf298_kcal"] = B.atct_dHf298_kJ * KJ; B["atct_unc_kcal"] = B.atct_unc_kJ * KJ
    B["compilation_minus_ATcT_kcal"] = np.where(has_atct, B.dHf_compilation_kcal - B.atct_dHf298_kcal, np.nan)
    # ---- curation: exclusions and replacements, each with its evidence category
    C = pd.read_csv(curation).set_index("id")
    B["curation_action"] = B.id.map(C.action).fillna(""); B["curation_category"] = B.id.map(C.category).fillna(""); B["curation_basis"] = B.id.map(C.basis).fillna("")
    B["curation_source"] = B.id.map(C.source).fillna(""); repl = B.id.map(C.value_kJ); repl_unc = B.id.map(C.unc_kJ)
    assert set(C.action) <= {"replace", "exclude", "keep"} and C.loc[C.action == "replace", "value_kJ"].notna().all()      # 'keep' only records the evidence category of an examined entry
    # ---- reference value actually used
    use_repl = (B.curation_action == "replace") & ~has_atct
    B["dHf_ref_kJ"] = np.where(has_atct, B.atct_dHf298_kJ, np.where(use_repl, repl, B.dHf_compilation_kJ)); B["dHf_ref_kcal"] = B.dHf_ref_kJ * KJ
    B["tier"] = np.where(has_atct, "A+", B.tier_compilation)
    B["reference_kind"] = np.where(has_atct, "ATcT " + B.atct_version.fillna(""), np.where(use_repl, "replaced: " + B.curation_source, "compilation median"))
    B["unc_ref_kcal"] = np.where(has_atct, B.atct_unc_kcal, np.where(use_repl, repl_unc * KJ, np.nan))    # uncertainty where the source states one (ATcT: 95 %; replaced values: as published)
    single = B.n_values == 1
    B["reference_basis"] = np.where(has_atct, "ATcT thermochemical network", np.where(single, "single value: " + B.sources, "median of " + B.n_values.astype(str) + " values (" + B.sources + ")"))
    B["source_kind_single"] = np.where(single & ~has_atct, B.sources.map(KIND), "")
    B["phase"] = "gas"; B["charge"] = 0; B["multiplicity"] = 1
    # ---- evaluation set
    elemental = B.smiles.isin(["[H][H]", "[HH]", "N#N", "O=O", "FF"]); multifrag = B.smiles.str.contains(r"\.", regex=True)
    reason = np.where(elemental, "elemental reference state (ΔfH° = 0 by definition)", np.where(multifrag, "multi-fragment SMILES (wrong formula)",
             np.where((B.tier == "X"), "discordant values without a majority", np.where(B.curation_action == "exclude", B.curation_category + ": " + B.curation_basis,
             np.where(~B.has_model_runs, "ATcT value available, but the molecule was not part of the model runs (discordant compilation values)", "")))))
    B["exclude_reason"] = reason; B["evaluate"] = B.exclude_reason == ""
    B["evaluate_as_compiled"] = ~elemental & ~multifrag & (B.tier_compilation != "X") & B.has_model_runs      # the compilation as it stands (median consensus, no override)
    # legacy column names used by the analysis scripts
    B["dHf_exp_kcal"] = B.dHf_ref_kcal; B["dHf_exp_kJ"] = B.dHf_ref_kJ; B["unc_kcal"] = np.where(has_atct, B.atct_unc_kcal, B.unc_proxy_kcal); B["value_source"] = B.reference_kind
    first = ["id", "name", "formula", "smiles", "smiles_original", "inchikey", "phase", "charge", "multiplicity", "dHf_ref_kcal", "dHf_ref_kJ", "unc_ref_kcal", "tier", "reference_kind", "reference_basis",
             "evaluate", "exclude_reason", "bains_row", "bains_name", "bains_smiles", "bains_values_kJ", "value_columns", "sources", "n_values", "n_sources", "dHf_compilation_kcal", "dHf_compilation_kJ",
             "spread_kcal", "spread_robust_kcal", "unc_proxy_kcal", "n_values_concordant", "outlier_columns", "tier_compilation", "compilation_ATcT_kJ", "source_kind_single",
             "atct_species", "atct_formula", "atct_state", "atct_id", "atct_species_number", "atct_smiles", "atct_version", "atct_dHf298_kJ", "atct_unc_kJ", "atct_dHf0_kJ", "atct_dHf298_kcal", "atct_unc_kcal",
             "atct_assignment", "compilation_minus_ATcT_kcal", "curation_action", "curation_category", "curation_basis", "curation_source", "evaluate_as_compiled"]
    B = B[first + [c for c in B.columns if c not in first]]
    B.to_csv(out, index=False)
    E = B[B.evaluate]
    print(f"rows {len(B)} | evaluation set {len(E)} | tiers {E.tier.value_counts().to_dict()} | ATcT assigned {int(has_atct.sum())} (evaluated {int((E.tier == 'A+').sum())}) | "
          f"replaced {int((use_repl & B.evaluate).sum())} | excluded by curation {int(((B.curation_action == 'exclude') & (B.exclude_reason.str.len() > 0)).sum())} | as-compiled set {int(B.evaluate_as_compiled.sum())}")
    return B

if __name__ == "__main__":
    main(*sys.argv[1:7])
