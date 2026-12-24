# Checks made for the second round of review (December 2026)

## (Z)-Diazene (B0006)

* Compilation of Bains et al., row 2815: two values, 150.552 kJ/mol (column Stewart) and 221.67 kJ/mol (column ATcT). They are
  discordant without a majority, so that the entry was in tier X when the potentials were run (October 2026); it has no model runs.
* ATcT TN 1.228, species number 1040: 221.78 ± 0.56 kJ/mol for (Z)-diazene; (E)-diazene 200.13 ± 0.27 kJ/mol. The compilation has no
  entry for (E)-diazene.
* The value 186.1 kJ/mol (44.48 kcal/mol) shown for this entry in the table of entries not evaluated is the median of the two compiled
  values, not the value of a source.
* The entry is assigned its ATcT value by structure (tier A+) and is not evaluated, because no calculation exists for it.

## 1,1,1,2-Tetrafluoroethane (B0266)

* Paulechka and Kazakov, J. Chem. Eng. Data 2019, 64, 4863 (DOI 10.1021/acs.jced.9b00386; read as the author manuscript PMC7754204 on
  24 December 2026): Table 3 lists the fluoroethanes CHF2CH3, CF3CH3, CHF2CH2F, CF3CF2H and CF3CF3; no isomer of C2H2F4 occurs in the
  tables or in the text. Hexafluoropropene: experimental −1151.8 ± 4.4, calculated −1150.6 kJ/mol; 1,1,1,3,3,3-hexafluoropropane:
  experimental −1406.1 ± 8.1, calculated −1409.2 kJ/mol.
* ATcT TN 1.228: the species table contains fluoroethane, 1,1-difluoroethane, 1,2-difluoroethane and hexafluoroethane, and no
  tetrafluoroethane.
* NIST Chemistry WebBook: no enthalpy of formation of the gas for this compound (checked for release 1.2).
* Computed values exist (Nagy et al., J. Phys. Chem. A 2014, DOI 10.1021/jp503492a; Ganyecz et al., J. Phys. Chem. A 2018, 122, 5993,
  DOI 10.1021/acs.jpca.8b00614); they were not used, because the benchmark admits ATcT values and measured values only.
* The entry stays excluded.

## Converged structures

See `analysis/geometry_audit.py`, `analysis/output/eval/geometry_audit_*.csv` and the change log of release 1.2.1.
The conformer generator of RDKit 2026.09.3 returns the Z isomer of formimidic acid for the string `N=CO` (function `conformers` of
`run_thermo_protocol.py`, seed 42); the nine runs made with the earlier release hold the E isomer.
