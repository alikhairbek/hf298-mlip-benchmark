#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Benchmark 1.2.1: documented changes of the file written by build_v12.py (release 1.2).

    python patch_v1_2_1.py ../hf298_benchmark.csv reference_curation.csv

No reference value, no tier and no membership of the evaluation set changes.  The changes follow from the second round of review and
from the audit of the converged structures (analysis/geometry_audit.py).

  B0006  (Z)-diazene        exclude_reason: states why the entry was not computed and gives the two compiled values and the ATcT value.
  B0266  1,1,1,2-tetrafluoroethane
                            curation_basis, curation_source, exclude_reason: the entry stays excluded; it is now recorded that neither
                            the evaluation of fluorinated compounds of Paulechka and Kazakov (J. Chem. Eng. Data 2019, 64, 4863) nor
                            ATcT TN 1.228 contains the species.
  B0970  2,3-dimethylbicyclo[2.2.1]heptane
                            smiles CC1C(C)[C@H]2CC[C@H]1C2 -> C[C@@H]1[C@@H]2CC[C@@H](C2)[C@H]1C.  The bridgehead descriptors of the
                            compiled string cannot be realised in a bicyclo[2.2.1]heptane (RDKit embeds the string only without
                            enforcing them), and the positions of the methyl groups are open.  The trans isomer (one methyl group exo,
                            one endo) has the lowest MMFF94 energy of the three diastereomers and is the structure to which all ten
                            methods converged.

Not changed: B0055, formimidic acid (smiles N=CO).  The string leaves the configuration of the C=N-H group open, and a SMILES string can
fix it only with an explicit hydrogen atom ([H]/N=C/O), which programs that count the neighbours of an atom treat differently.  The
configuration of the benchmark structure is E, that of the conformer of lowest enthalpy of ATcT TN 1.228 (state label anti-syn); it is
recorded in analysis/geometry_audit.py and in benchmark_README.md.  The reference value is that of the equilibrium mixture, as before.

smiles_original, n_diastereomers and stereo_assumed are left as build_benchmark.py wrote them: stereo_assumed marks the entries whose
configuration was assigned by the enumeration of that script.  The runs of the potentials were made with the strings of
legacy/benchmark_v1.1_as_run.csv; analysis/geometry_audit.py takes the atom order of the stored structures from that file.
"""
import sys, csv

REASON_B0006 = ("ATcT value available (TN 1.228: 221.78 +/- 0.56 kJ/mol), but the molecule was not computed: the two compiled values, 150.6 and 221.67 kJ/mol, "
                "are discordant, so that the entry was in tier X when the potentials were run")
SMILES = {"B0970": ("CC1C(C)[C@H]2CC[C@H]1C2", "C[C@@H]1[C@@H]2CC[C@@H](C2)[C@H]1C")}
BASIS_OLD = ("the compiled value, -697 kJ/mol, is the enthalpy of formation of trifluoromethane (ATcT TN 1.228: -696.21 +/- 0.40 kJ/mol); for 1,1,1,2-tetrafluoroethane "
             "no measured value exists, the evaluated estimate from reaction enthalpies is -214.1 +/- 2 kcal/mol")
BASIS_NEW = BASIS_OLD + "; the species is not among the fluorinated compounds evaluated by Paulechka and Kazakov and is not in ATcT TN 1.228"
SOURCE_OLD = "Chen, Rodgers, Chao, Wilhoit and Zwolinski, J. Phys. Chem. Ref. Data 1975, 4, 441; ATcT TN 1.228"
SOURCE_NEW = SOURCE_OLD + "; Paulechka and Kazakov, J. Chem. Eng. Data 2019, 64, 4863"
CATEGORY = "i: documentary evidence (value of another species)"

def read(path):
    with open(path, newline="", encoding="utf-8") as f: return list(csv.reader(f))
def write(path, rows):
    with open(path, "w", newline="", encoding="utf-8") as f: csv.writer(f, lineterminator="\n").writerows(rows)
def put(r, j, old, new):
    assert r[j] in (old, new), (r[0], r[j][:80])
    if r[j] != new: r[j] = new; return 1
    return 0

def main(benchmark, curation):
    """both files are edited as text (csv module), so that no number is re-formatted"""
    rows = read(benchmark); h = {c: j for j, c in enumerate(rows[0])}; n = 0
    for r in rows[1:]:
        i = r[h["id"]]
        if i == "B0006":
            assert r[h["tier"]] == "A+" and r[h["evaluate"]] == "False" and r[h["atct_dHf298_kJ"]] == "221.78" and r[h["bains_values_kJ"]] == "Stewart=150.552;ATcT=221.67"
            n += put(r, h["exclude_reason"], "ATcT value available, but the molecule was not part of the model runs (discordant compilation values)", REASON_B0006)
        if i in SMILES:
            assert r[h["smiles_original"]] == SMILES[i][0]; n += put(r, h["smiles"], *SMILES[i])
        if i == "B0266":
            assert r[h["evaluate"]] == "False" and r[h["curation_action"]] == "exclude" and r[h["curation_category"]] == CATEGORY
            n += put(r, h["curation_basis"], BASIS_OLD, BASIS_NEW) + put(r, h["curation_source"], SOURCE_OLD, SOURCE_NEW)
            n += put(r, h["exclude_reason"], CATEGORY + ": " + BASIS_OLD, CATEGORY + ": " + BASIS_NEW)
    write(benchmark, rows)
    with open(curation, encoding="utf-8", newline="") as f: lines = f.read().split("\n")          # one line of text is changed; the quoting of the file is kept
    m = 0
    for k, line in enumerate(lines):
        if line.startswith("B0266,") and BASIS_NEW not in line:
            assert line.count(BASIS_OLD) == 1 and line.count(SOURCE_OLD) == 1
            lines[k] = line.replace(BASIS_OLD, BASIS_NEW).replace(SOURCE_OLD, SOURCE_NEW); m += 2
    with open(curation, "w", encoding="utf-8", newline="") as f: f.write("\n".join(lines))
    print(f"{benchmark}: {n} cells changed | {curation}: {m} cells changed | rows {len(rows) - 1} | evaluation set {sum(r[h['evaluate']] == 'True' for r in rows[1:])}")

if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2])
