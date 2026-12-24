#!/usr/bin/env python3
"""Audit of the converged structures (added in release 1.2.1).

Every structure stored in raw_results/<model>.jsonl, and every structure re-optimised with wB97M-V/def2-TZVPD, is compared with the
benchmark structure in two respects.

1. Constitution.  The atoms of a record are in the order of RDKit's AddHs(MolFromSmiles(smiles)) for the SMILES string with which the
   run was made (legacy/benchmark_v1.1_as_run.csv; checked here for every record), so that every bond of the molecular graph can be
   measured.  With the single-bond covalent radii of Cordero et al. (Dalton Trans. 2008, 2832; H 0.31, C 0.76, N 0.71, O 0.66,
   F 0.57 A) the ratio d / (r_i + r_j) is formed for every pair of atoms:
       elongated bond : a bonded pair with a ratio above 1.30 (the bond is broken or strongly stretched)
       new contact    : a non-bonded pair with a ratio below 1.15 (a bond that the SMILES string does not contain)
   The largest ratio of a bonded pair in the structures optimised with wB97M-V/def2-TZVPD is printed for orientation.

2. Configuration.  Double-bond and tetrahedral configurations are perceived from the coordinates (RDKit, AssignStereochemistryFrom3D)
   and compared, element by element, with those that the SMILES string specifies.  The mirror image of a structure counts as the same
   structure.  A configuration that the SMILES string leaves open is reported separately when it is a real degree of freedom: a double
   bond, or a tetrahedral atom with at least two bonds outside rings.  Atoms with three or four ring bonds (bridgeheads of cages and
   propellanes) are not reported; the ring system fixes their configuration, and descriptors derived from coordinates are not
   reliable for them.

For two entries the SMILES string of the runs does not define the configuration, and the converged structure is compared with the
benchmark structure through the canonical SMILES string:
    formimidic acid (B0055)   the string N=CO leaves the C=N-H group open.  The benchmark structure is the E isomer, the conformer of
                              lowest enthalpy of ATcT TN 1.228 (state label anti-syn); see CONFIGURATION below.
    2,3-dimethylbicyclo[2.2.1]heptane (B0970)
                              the bridgehead descriptors of the compiled string cannot be realised, so that RDKit embedded it without
                              enforcing them, and the positions of the methyl groups are open.  From release 1.2.1 on the released file
                              gives the trans isomer, which has the lowest MMFF94 energy of the three diastereomers.

3. Conformer ensembles.  The number of conformers that the conformer generator returned after pruning (n_conf_embedded) is stored in
   every record.  It depends on the release of RDKit, so that the number of molecules for which it differs from the UMA-m run shows
   which runs were made with another release (docs/SOFTWARE_VERSIONS.md).

Output (analysis/output):
    eval/geometry_audit_per_structure.csv   one row per method and molecule
    eval/geometry_audit_flagged.csv         the structures with a changed constitution or configuration, and the open configurations
    tables/tableS27_geometry_audit.csv      summary per method
    tables/tableS28_geometry_flagged.csv    list of the flagged structures of the evaluation set
"""
import json, sys
import numpy as np, pandas as pd
from pathlib import Path
from rdkit import Chem, rdBase
sys.path.insert(0, str(Path(__file__).resolve().parent))
import core
from core import MODELS, LABEL, OUT, EVAL, ROOT

# configuration of a benchmark structure that the SMILES string of the released file cannot express without an explicit hydrogen atom
CONFIGURATION = {"B0055": "[H]/N=C/O"}
RCOV = {"H": 0.31, "C": 0.76, "N": 0.71, "O": 0.66, "F": 0.57}
ELONGATED, CONTACT = 1.30, 1.15
TAB = OUT / "tables"

def mol_h(smiles):
    m = Chem.MolFromSmiles(smiles)
    return Chem.AddHs(m)

def with_coordinates(m, X):
    """copy of m whose configuration is perceived from the coordinates X (atom order of m)"""
    q = Chem.Mol(m); Chem.RemoveStereochemistry(q); q.RemoveAllConformers()
    c = Chem.Conformer(q.GetNumAtoms())
    for i, p in enumerate(X): c.SetAtomPosition(i, (float(p[0]), float(p[1]), float(p[2])))
    q.AddConformer(c); Chem.AssignStereochemistryFrom3D(q)
    return q

def elements(m):
    """{(kind, index of the atom or bond): descriptor or None} for double bonds and tetrahedral atoms"""
    out = {}
    for s in Chem.FindPotentialStereo(m, cleanIt=False, flagPossible=True):
        kind = {Chem.StereoType.Atom_Tetrahedral: "atom", Chem.StereoType.Bond_Double: "bond"}.get(s.type)
        if kind: out[(kind, int(s.centeredOn))] = str(s.descriptor) if s.specified == Chem.StereoSpecified.Specified else None
    return out

def is_open(m, kind, idx):
    """a configuration that is a real degree of freedom when the SMILES string does not specify it"""
    if kind == "bond": return True
    return sum(1 for b in m.GetAtomWithIdx(idx).GetBonds() if not b.IsInRing()) >= 2

def canonical(m):
    """canonical isomeric SMILES, identical for a structure and its mirror image"""
    a = Chem.MolToSmiles(m); q = Chem.Mol(m)
    for at in q.GetAtoms():
        t = at.GetChiralTag()
        if t == Chem.ChiralType.CHI_TETRAHEDRAL_CW: at.SetChiralTag(Chem.ChiralType.CHI_TETRAHEDRAL_CCW)
        elif t == Chem.ChiralType.CHI_TETRAHEDRAL_CCW: at.SetChiralTag(Chem.ChiralType.CHI_TETRAHEDRAL_CW)
    return min(a, Chem.MolToSmiles(q))

def constitution(m, X, symbols):
    n = len(symbols); r = np.array([RCOV[s] for s in symbols]); D = np.linalg.norm(X[:, None, :] - X[None, :, :], axis=2)
    R = D / (r[:, None] + r[None, :]); bonded = np.zeros((n, n), bool)
    for b in m.GetBonds(): i, j = b.GetBeginAtomIdx(), b.GetEndAtomIdx(); bonded[i, j] = bonded[j, i] = True
    iu = np.triu_indices(n, 1); rb = R[iu][bonded[iu]]; rn = R[iu][~bonded[iu]]
    out = dict(n_bonds=int(bonded[iu].sum()), n_elongated=int((rb > ELONGATED).sum()), n_contacts=int((rn < CONTACT).sum()),
               max_bond_ratio=float(rb.max()) if len(rb) else np.nan, min_nonbond_ratio=float(rn.min()) if len(rn) else np.nan)
    if len(rb):
        k = int(np.argmax(np.where(bonded[iu], R[iu], -1))); i, j = iu[0][k], iu[1][k]
        out["longest_bond"] = f"{symbols[i]}{i + 1}-{symbols[j]}{j + 1} {D[i, j]:.2f} A"
    return out

def configuration(m_ref, X, expected=None):
    """m_ref: molecule with hydrogens and the configuration of the SMILES string of the run; X: coordinates in its atom order;
    expected: SMILES string of the benchmark structure where the string of the run does not define the configuration"""
    q = with_coordinates(m_ref, X); can = canonical(q); e3 = elements(q); kind = []
    if expected is not None:
        m_exp = mol_h(expected); ee = elements(m_exp); spec = [k for k, v in ee.items() if v is not None]
        status = "retained" if can == canonical(m_exp) else "changed"
        if status == "changed": kind.append(("double-bond configuration" if all(k[0] == "bond" for k in spec) else "configuration") + " differs from that of the benchmark structure")
        return dict(n_specified=len(spec), n_double_bonds_specified=sum(k[0] == "bond" for k in spec), n_centres_specified=sum(k[0] == "atom" for k in spec),
                    configuration=status, change_kind="; ".join(kind), n_double_bonds_changed=0, n_centres_changed=0, n_not_assignable=0, mirror_image=False,
                    n_open=0, open_kind="", smiles_3d=can, same_canonical_smiles=status == "retained", string_of_the_run_defines_configuration=False)
    er = elements(m_ref); spec = [k for k, v in er.items() if v is not None]
    bonds_changed = [k for k in spec if k[0] == "bond" and e3.get(k) is not None and e3[k] != er[k]]
    lost = [k for k in spec if e3.get(k) is None]
    at = [k for k in spec if k[0] == "atom" and e3.get(k) is not None]; inv = [k for k in at if e3[k] != er[k]]
    atoms_changed = [] if len(inv) in (0, len(at)) else (inv if len(inv) <= len(at) / 2 else [k for k in at if k not in inv])
    mirror = bool(at) and len(inv) == len(at)
    open_el = [k for k, v in er.items() if v is None and e3.get(k) is not None and is_open(m_ref, *k)]
    if bonds_changed: kind.append("double-bond configuration changed")
    if atoms_changed: kind.append("configuration of a stereocentre changed")
    if bonds_changed or atoms_changed: status = "changed"
    elif lost: status = "not assignable"; kind.append("configuration not assignable")
    else: status = "retained" if spec else "none specified"
    return dict(n_specified=len(spec), n_double_bonds_specified=sum(k[0] == "bond" for k in spec), n_centres_specified=sum(k[0] == "atom" for k in spec),
                configuration=status, change_kind="; ".join(kind), n_double_bonds_changed=len(bonds_changed), n_centres_changed=len(atoms_changed), n_not_assignable=len(lost),
                mirror_image=mirror, n_open=len(open_el), open_kind=";".join(sorted({k[0] for k in open_el})), smiles_3d=can,
                same_canonical_smiles=can == canonical(m_ref), string_of_the_run_defines_configuration=True)

def audit(smiles_run, symbols, X, expected=None):
    m = mol_h(smiles_run); sym = [a.GetSymbol() for a in m.GetAtoms()]
    if sym != list(symbols): return dict(order_ok=False)
    out = dict(order_ok=True); out.update(constitution(m, X, sym))
    out.update(configuration(m, X, expected))
    return out

def main():
    B = core.benchmark(); run = pd.read_csv(ROOT / "legacy" / "benchmark_v1.1_as_run.csv").set_index("id").smiles
    B["smiles_run"] = B.id.map(run).fillna(B.smiles); info = B.set_index("id")
    EXPECTED = dict(CONFIGURATION); EXPECTED.update({r.id: r.smiles for r in B.itertuples() if r.smiles_run != r.smiles})   # benchmark structure where the string of the runs does not define it
    print("RDKit", rdBase.rdkitVersion, "| benchmark structures that the string of the runs does not define:", {i: (info.smiles_run[i], EXPECTED[i]) for i in EXPECTED})
    rows = []
    for m in MODELS:
        ev = pd.read_csv(EVAL / f"{m}_evaluated.csv").set_index("id")
        for i, r in core.raw_records(m).items():
            row = dict(method=LABEL[m], model=m, id=i, name=info.name[i], tier=info.tier[i], in_statistics=i in ev.index,
                       err_cv=float(ev.err_cv[i]) if i in ev.index else np.nan, converged=r.get("converged"), n_imag=r.get("n_imag"), n_conf_embedded=r.get("n_conf_embedded"))
            if r.get("positions") is None: row["structure"] = False; rows.append(row); continue
            row["structure"] = True; row.update(audit(info.smiles_run[i], r["symbols"], np.array(r["positions"], float), EXPECTED.get(i))); rows.append(row)
    # structures re-optimised with the functional (atom order of the UMA-m record, from which the optimisation started)
    uma = core.raw_records("uma-m")
    with open(ROOT / "raw_results" / "dft_wb97mv_def2tzvpd" / "dft_optfreq.jsonl") as f:
        for l in f:
            r = json.loads(l); i = r["id"]
            if not i.startswith("B") or r.get("positions_opt") is None: continue
            row = dict(method="ωB97M-V/def2-TZVPD", model="dft", id=i, name=info.name[i], tier=info.tier[i], in_statistics=True, err_cv=np.nan,
                       converged=r.get("opt_converged"), n_imag=int(np.sum(np.array(r.get("freqs_cm", []), float) < 0)), structure=True)
            row.update(audit(info.smiles_run[i], uma[i]["symbols"], np.array(r["positions_opt"], float), EXPECTED.get(i))); rows.append(row)
    A = pd.DataFrame(rows); S = A[A.structure].copy()
    assert bool(S.order_ok.all()), "atom order of a record differs from the SMILES string"
    S["constitution"] = np.select([(S.n_elongated > 0) & (S.n_contacts > 0), S.n_elongated > 0, S.n_contacts > 0], ["elongated bond and new contact", "elongated bond", "new contact"], "retained")
    S["flag"] = (S.constitution != "retained") | S.configuration.isin(["changed", "not assignable"])
    S.drop(columns=["order_ok", "structure"]).to_csv(EVAL / "geometry_audit_per_structure.csv", index=False)
    print("records:", len(A), "| with a structure:", len(S), "| methods:", S.model.nunique())
    # consistency of the element-wise comparison with the comparison of canonical SMILES strings
    print("identical canonical SMILES but configuration not retained:", int((S.same_canonical_smiles & ~S.configuration.isin(["retained", "none specified"]) & ~S.id.isin(EXPECTED)).sum()),
          "| configuration changed but identical canonical SMILES:", int(((S.configuration == "changed") & S.same_canonical_smiles & ~S.id.isin(EXPECTED)).sum()),
          "| retained with different canonical SMILES (descriptors at atoms that the SMILES string leaves open):", S[~S.same_canonical_smiles & S.configuration.isin(["retained", "none specified"]) & ~S.id.isin(EXPECTED)].id.nunique(), "molecules")
    print("largest ratio of a bonded pair with the functional:", round(S[S.model == "dft"].max_bond_ratio.max(), 3), "| smallest ratio of a non-bonded pair:", round(S[S.model == "dft"].min_nonbond_ratio.min(), 3))
    # ---- entries whose string does not define the configuration: which stereoisomer did each method compute?
    for i in EXPECTED:
        g = S[(S.id == i) & (S.model != "dft")]
        print("configuration not defined by the string of the runs:", i, info.name[i], "|", info.smiles_run[i], "| benchmark structure", EXPECTED[i], "|",
              g.groupby(["configuration", "smiles_3d"]).model.apply(lambda s: ",".join(s)).to_dict())
    op = S[(S.n_open > 0) & S.in_statistics]
    print("further configurations that a SMILES string leaves open:", sorted(op.id.unique()))
    # ---- summary per method
    ref_conf = S[S.model == "uma-m"].set_index("id").n_conf_embedded
    out = []
    for key in MODELS + ["dft"]:
        g = S[(S.model == key) & S.in_statistics]; lab = g.method.iloc[0]
        row = {"Method": lab, "Structures": len(g), "Constitution retained": int((g.constitution == "retained").sum()),
               "Elongated bond": int((g.n_elongated > 0).sum()), "New contact": int((g.n_contacts > 0).sum()),
               "Largest ratio of a bonded pair": f"{g.max_bond_ratio.max():.2f}",
               "Structures with a configuration specified by the SMILES string": int(((g.n_specified > 0) & g.string_of_the_run_defines_configuration).sum()),
               "Configuration changed": int((g.configuration == "changed").sum()), "Configuration not assignable": int((g.configuration == "not assignable").sum())}
        if key != "dft":
            a = g.set_index("id").n_conf_embedded; b = ref_conf.reindex(a.index)
            row["Different number of conformers than in the UMA-m run"] = int(((a != b) & a.notna() & b.notna()).sum())
            ok = g[~g.flag]
            row["u95, all structures"] = f"{core.metrics(g.err_cv)['u95']:.2f}"; row["u95, without the flagged structures"] = f"{core.metrics(ok.err_cv)['u95']:.2f}"; row["Flagged"] = int(g.flag.sum())
        else:
            row["Different number of conformers than in the UMA-m run"] = "–"
            row["u95, all structures"] = row["u95, without the flagged structures"] = "–"; row["Flagged"] = int(g.flag.sum())
        out.append(row)
    T = pd.DataFrame(out)[["Method", "Structures", "Constitution retained", "Elongated bond", "New contact", "Largest ratio of a bonded pair", "Structures with a configuration specified by the SMILES string",
                           "Configuration changed", "Configuration not assignable", "Flagged", "u95, all structures", "u95, without the flagged structures",
                           "Different number of conformers than in the UMA-m run"]]
    T.to_csv(TAB / "tableS27_geometry_audit.csv", index=False); print(T.to_string())
    one = S[(S.model == "uma-m") & S.in_statistics]
    d = one[one.string_of_the_run_defines_configuration & (one.n_specified > 0)]
    print("evaluation set (UMA-m records): molecules whose SMILES string specifies a configuration", len(d), "| specified double bonds", int(d.n_double_bonds_specified.sum()),
          "| specified stereocentres", int(d.n_centres_specified.sum()))
    cage = one[~one.same_canonical_smiles & one.configuration.isin(["retained", "none specified"]) & one.string_of_the_run_defines_configuration]
    print("molecules whose SMILES string has no descriptor at ring-fusion atoms (one configuration possible):", [(r.id, r.name) for r in cage.itertuples()])
    e1 = S[(S.model == "egret-1") & S.in_statistics].set_index("id").n_conf_embedded; e1e = S[(S.model == "egret-1e") & S.in_statistics].set_index("id").n_conf_embedded
    d1 = set(e1.index[e1 != ref_conf.reindex(e1.index)]); d1e = set(e1e.index[e1e != ref_conf.reindex(e1e.index)])
    order = [i for i in core.raw_records("egret-1e")]; pos = [k for k, i in enumerate(order) if i in d1e]
    print("different number of conformers: Egret-1", len(d1), "| Egret-1e", len(d1e), "| of the latter also different in Egret-1:", len(d1 & d1e),
          "| position of the first such record in the Egret-1e file:", (min(pos) + 1) if pos else None, "of", len(order),
          "| among the records after it, molecules that differ in Egret-1 but not in Egret-1e:", len([i for i in order[min(pos):] if i in d1 and i not in d1e]) if pos else None)
    tot = S[S.in_statistics & (S.model != "dft")]
    print("structures of the ten methods in the statistics:", len(tot), "| all stored structures:", int((S.model != "dft").sum()), "| mirror images:", int(tot.mirror_image.sum()))
    # ---- list of flagged structures and of open configurations
    F = S[(S.flag | (S.n_open > 0))].copy()
    F["what"] = np.where(F.flag, np.where(F.constitution != "retained", F.constitution, "configuration " + F.configuration), "configuration left open by the SMILES string")
    F.sort_values(["model", "id"]).drop(columns=["order_ok", "structure"]).to_csv(EVAL / "geometry_audit_flagged.csv", index=False)
    L = F[F.in_statistics & F.flag].copy(); order = {m: k for k, m in enumerate(MODELS + ["dft"])}
    L["k"] = L.model.map(order); L = L.sort_values(["k", "id"])
    def change(r):
        p = []
        if r.n_elongated: p.append(f"{int(r.n_elongated)} elongated bond{'s' if r.n_elongated > 1 else ''} (largest ratio {r.max_bond_ratio:.2f})")
        if r.n_contacts: p.append(f"{int(r.n_contacts)} new contact{'s' if r.n_contacts > 1 else ''} (smallest ratio {r.min_nonbond_ratio:.2f})")
        if r.change_kind: p.append(r.change_kind)
        return "; ".join(p)
    L2 = pd.DataFrame({"Method": L.method, "ID": L.id, "Name in the compilation": L.name, "Tier": L.tier.replace({"A+": "ATcT"}), "Change": L.apply(change, axis=1),
                       "Deviation": L.err_cv.map(lambda v: "–" if not np.isfinite(v) else f"{v:+.1f}")})
    L2.to_csv(TAB / "tableS28_geometry_flagged.csv", index=False); print(L2.to_string())
    print("flagged structures in the statistics:", len(L2), "| by method:", L.groupby("method", sort=False).size().to_dict())

if __name__ == "__main__":
    main()
