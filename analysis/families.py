#!/usr/bin/env python3
"""Chemical families for the family-level (cluster) bootstrap.

Molecules of one homologous or functional family are not independent test cases: their reference values often come from the same laboratory and
their model errors share a cause.  A family is defined here by the set of functional groups present and the ring class, independent of chain
length and branching, so that, for example, all acyclic alkanols form one family and all nitroarenes another.  Writes output/families.csv.
"""
import sys; from pathlib import Path as _P; sys.path.insert(0, str(_P(__file__).resolve().parent))
import pandas as pd
from rdkit import Chem, RDLogger
from core import benchmark, OUT
RDLogger.DisableLog("rdApp.*")

GROUPS = [("alkene", "[CX3]=[CX3]"), ("alkyne", "[CX2]#[CX2]"), ("cumulene", "[CX2](=[#6,#7,#8])=[#6,#7,#8]"), ("arene", "c"),
          ("alcohol", "[CX4][OX2H]"), ("phenol-enol", "[c,$([CX3]=[CX3])][OX2H]"), ("ether", "[#6][OX2][#6]"), ("peroxide", "[OX2][OX2]"),
          ("aldehyde", "[CX3H1](=O)[#6,#1]"), ("ketone", "[#6][CX3](=O)[#6]"), ("acid", "[CX3](=O)[OX2H1]"), ("ester", "[CX3](=O)[OX2][#6]"),
          ("amine", "[NX3;!$(N-[CX3]=[O,N]);!$(N-[#7,#8])][#6]"), ("amide", "[NX3][CX3]=[OX1]"), ("nitrile", "[CX2]#[NX1]"), ("isocyanide", "[C-]#[N+]"),
          ("heterocumulene", "[#7,#8]=C=[#7,#8]"), ("nitro", "[#6,#7][N+](=O)[O-]"), ("nitrate-nitrite", "[OX2][$([N+](=O)[O-]),$(N=O)]"), ("nitroso", "[#6,#7][NX2]=O"),
          ("azide-diazo", "[$([N-]=[N+]=*),$(*=[N+]=[N-]),$([NX1]#[N+]-*)]"), ("azo", "[NX2]=[NX2]"), ("hydrazine", "[NX3][NX3]"),
          ("N-oxide", "[#7+;!$([N+](=O)[O-])][O-]"), ("oxime", "[CX3]=[NX2][OX2]"), ("imine", "[CX3]=[NX2;!$(N-[#8])]"), ("N-O single", "[NX3][OX2]"),
          ("aza-arene", "n"), ("oxa-arene", "o"), ("fluoro", "[#6]F"), ("N-F", "[#7]F"), ("O-F", "[#8]F"), ("small ring", "[r3,r4]")]
PATT = [(n, Chem.MolFromSmarts(s)) for n, s in GROUPS]

def family(smiles):
    m = Chem.MolFromSmiles(smiles); g = [n for n, p in PATT if m.HasSubstructMatch(p)]
    if m.GetRingInfo().NumRings() and not any(a.GetIsAromatic() for a in m.GetAtoms()): g.append("alicyclic")
    nF = sum(a.GetSymbol() == "F" for a in m.GetAtoms()); nH = sum(a.GetTotalNumHs() for a in m.GetAtoms())
    if nF and nH == 0: g.append("perfluoro")
    if m.GetNumHeavyAtoms() <= 2: g.append("one or two heavy atoms")
    return " + ".join(sorted(g)) if g else "acyclic alkane"

if __name__ == "__main__":
    B = benchmark(); F = pd.DataFrame({"id": B.id, "family": [family(s) for s in B.smiles]})
    F.to_csv(OUT / "families.csv", index=False)
    E = F[F.id.isin(B[B.evaluate].id)]; vc = E.family.value_counts()
    print(f"{len(vc)} families in the evaluation set; largest: {vc.head(8).to_dict()}; singletons: {(vc == 1).sum()}")
