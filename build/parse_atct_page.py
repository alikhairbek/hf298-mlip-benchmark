#!/usr/bin/env python3
"""Parse a saved copy of the ATcT species page into tables.

    python parse_atct_page.py "ATcT Thermochemical Values ver. 1.228.html" atct_tn1228

The page (https://atct.anl.gov/Thermochemical%20Data/version%201.228/index.php, saved from the browser as HTML) lists, for every
species of the Thermochemical Network, the name, formula and state label, a SMILES string (alt text of the structure image), the
enthalpies of formation at 0 K and 298.15 K, their 95 % uncertainty and the ATcT ID.  Two files are written:

  <prefix>_all_species.csv                 every row of the page
  <prefix>_gas_HCNOF_closed_shell.csv      gas-phase, neutral, closed-shell species made of H, C, N, O, F only, with RDKit identifiers
                                           (standard InChIKey, fixed-H InChIKey, canonical SMILES); conformer-, state- and
                                           nuclear-spin-specific entries of one structure are all kept and labelled
"""
import sys, re, html
import numpy as np, pandas as pd
from rdkit import Chem, RDLogger
from rdkit.Chem import inchi, rdMolDescriptors
RDLogger.DisableLog("rdApp.*")

def clean(s): return html.unescape(re.sub(r"<[^>]+>", " ", s)).replace("\xa0", " ").strip()

def parse(path):
    t = open(path, encoding="utf-8", errors="replace").read()
    ver = re.search(r"based on version ([\d.]+[a-z]?) of the Thermochemical Network", t)
    date = re.search(r"\(as of ([\d/]+)\)", t)
    rows = []
    for m in re.finditer(r'<tr id="([^"]*)">(.*?)</tr>', t, flags=re.S):
        rid, body = m.group(1), m.group(2)
        g = lambda cls: (re.search(r'<span class="%s">(.*?)</span>' % cls, body, flags=re.S) or [None, ""])[1]
        fm = re.search(r'<span class="Formula">.*?<button[^>]*>(.*?)</button>', body, flags=re.S)
        alt = re.search(r'<img[^>]*alt="([^"]*)"', body); sp = re.search(r"species_number=(\d+)", body)
        fp = clean(fm.group(1)) if fm else ""; ph = re.match(r"^(.*?)\s*\(([^()]*)\)\s*$", fp)
        unc = clean(g("Uncert")).replace("±", "").strip()
        rows.append(dict(species_number=int(sp.group(1)) if sp else np.nan, name=re.sub(r"\s+", " ", clean(g("Name"))), formula=ph.group(1) if ph else fp,
                         state=ph.group(2) if ph else "", smiles_atct=html.unescape(alt.group(1)) if alt else "",
                         dHf0_kJ=pd.to_numeric(clean(g("DHf0")), errors="coerce"), dHf298_kJ=pd.to_numeric(clean(g("DHf298")), errors="coerce"),
                         unc_kJ=pd.to_numeric(unc, errors="coerce"), unc_exact="exact" in unc, atct_id=clean(g("ATcTID"))))
    A = pd.DataFrame(rows); A["tn_version"] = ver.group(1) if ver else ""; A["tn_date"] = date.group(1) if date else ""
    return A

def identifiers(smi):
    m = Chem.MolFromSmiles(smi) if isinstance(smi, str) and smi else None
    if m is None: return dict(parsed=False)
    fx = Chem.MolToInchi(m, options="/FixedH")
    return dict(parsed=True, elements_ok={a.GetSymbol() for a in m.GetAtoms()} <= {"H", "C", "N", "O", "F"},
                net_charge=sum(a.GetFormalCharge() for a in m.GetAtoms()), n_radical_electrons=sum(a.GetNumRadicalElectrons() for a in m.GetAtoms()),
                n_fragments=len(Chem.GetMolFrags(m)), smiles_canonical=Chem.MolToSmiles(m), smiles_flat=Chem.MolToSmiles(m, isomericSmiles=False),
                inchikey=inchi.MolToInchiKey(m), inchikey_fixedH=Chem.InchiToInchiKey(fx) if fx else None, hill=rdMolDescriptors.CalcMolFormula(m))

def candidates(A):
    I = pd.DataFrame([identifiers(s) for s in A.smiles_atct]); G = pd.concat([A.reset_index(drop=True), I], axis=1)
    G = G[G.state.fillna("").str.match(r"^g(,|$)") & G.parsed.fillna(False)]
    G = G[G.elements_ok & (G.net_charge == 0) & (G.n_radical_electrons == 0) & (G.n_fragments == 1) & ~G.formula.fillna("").str.contains(r"[+\-]\s*$|\]\s*[+\-]", regex=True)].copy()
    G["excited_state"] = G.state.str.contains("triplet|quartet|quintet", regex=True)        # labelled states above the singlet ground state
    G["equilibrium_entry"] = G.state.eq("g")                                              # the species as such (ground state, conformers at equilibrium)
    return G.drop(columns=["parsed", "elements_ok", "net_charge", "n_radical_electrons", "n_fragments"])

if __name__ == "__main__":
    A = parse(sys.argv[1]); pre = sys.argv[2]
    A.to_csv(f"{pre}_all_species.csv", index=False)
    G = candidates(A); G.to_csv(f"{pre}_gas_HCNOF_closed_shell.csv", index=False)
    print(f"ATcT TN {A.tn_version.iloc[0]} ({A.tn_date.iloc[0]}): {len(A)} rows; gas-phase rows {int(A.state.fillna('').str.match(r'^g(,|$)').sum())}; "
          f"neutral closed-shell HCNOF gas entries {len(G)} = {G[~G.excited_state].inchikey_fixedH.nunique()} distinct ground-state structures")
