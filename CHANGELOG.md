# Changelog

## Release 1.2.1 (second revision of the manuscript, December 2026)

No reference value, no tier and no member of the evaluation set changes, and every table and figure of the paper is reproduced
unchanged. Every table file and every figure (PNG, TIFF) written by `analysis/run_all.sh` is identical to that of release 1.2, except
for the text cells named below.

### Audit of the converged structures (new)

* `analysis/geometry_audit.py` compares every stored structure of the ten methods (15 640) and the 116 structures optimised with
  ωB97M-V/def2-TZVPD with the benchmark structure: constitution (ratio of every interatomic distance to the sum of the covalent
  radii; elongated bond above 1.30, new contact below 1.15) and configuration (double bonds and stereocentres perceived from the
  coordinates with RDKit). Output: `analysis/output/eval/geometry_audit_per_structure.csv`, `geometry_audit_flagged.csv`, and
  `analysis/output/tables/tableS27_geometry_audit.csv`, `tableS28_geometry_flagged.csv` (Tables S27 and S28 of the paper).
* Result: UMA, AIMNet2, MACE-OFF23, Egret-1, Egret-1e and the functional retain the constitution of every structure that enters the
  statistics and every configuration that a SMILES string specifies. ANI-2x: 27 structures with an elongated bond (21 of them of
  compounds with an N–F bond), (E)-azoxybenzene converted into the Z isomer, linear difluorodiazene. ANI-1ccx: dissociated ozone,
  (E)-azoxybenzene converted into the Z isomer. GFN2-xTB: two structures with an elongated bond. All these records remain in the
  statistics; u95 without them: ANI-2x 21.84 (all: 28.91), ANI-1ccx 8.70 (9.29), GFN2-xTB 23.74 (23.98) kcal/mol.
* Two SMILES strings of the compilation do not define the configuration (see `benchmark_README.md`):
  2,3-dimethylbicyclo[2.2.1]heptane (B0970; all ten methods converged to the trans isomer) and formimidic acid (B0055; nine methods
  converged to the E isomer, Egret-1 to the Z isomer; without this record u95 of Egret-1 on the ATcT tier is 8.49 instead of 8.47 kcal/mol).

### Benchmark file 1.2.1 (`build/patch_v1_2_1.py`)

* B0970, 2,3-dimethylbicyclo[2.2.1]heptane: `smiles` now describes the trans isomer (`C[C@@H]1[C@@H]2CC[C@@H](C2)[C@H]1C`); the
  compiled string (kept in `smiles_original`) carries bridgehead descriptors that cannot be realised.
* B0006, (Z)-diazene: `exclude_reason` states that the molecule was not computed, with the two discordant compiled values
  (150.6 and 221.67 kJ/mol) and the ATcT value (221.78 ± 0.56 kJ/mol).
* B0266, 1,1,1,2-tetrafluoroethane: `curation_basis`, `curation_source` and `exclude_reason` record that neither the evaluation of
  Paulechka and Kazakov (J. Chem. Eng. Data 2019, 64, 4863) nor ATcT TN 1.228 contains the species; the entry stays excluded
  (`build/reference_curation.csv` changed accordingly).

### Documentation

* `docs/SOFTWARE_VERSIONS.md`: the day on which each of the ten runs was completed (from the archived notebooks and result files),
  and the evidence in the records for the change of the RDKit release on 9 October 2026.
* `docs/revision_R2_checks.md`: what was checked for the second round of review.
* `.gitignore`: the folder `build/` is tracked (the Python template of the file ignored every folder of that name).

## Release 1.2 (revision of the manuscript, December 2026)

### Correction of the protocol (protocol version 1.2)

Releases 1.0 and 1.1 counted the zero-point vibrational energy twice. `run_thermo_protocol.py` computed
ΔfH°(0 K) from TAE0 = Σ n E(atom) − E(M) − ZPVE and then added `H298_minus_E`, the ASE enthalpy relative to the electronic energy,
which itself contains the ZPVE. The correct increment is [H(298.15 K) − H(0 K)] = `H298_minus_E` − `zpve`. The equations of the
manuscript were correct; the code was not.

* The part of the error that is additive in the elements was absorbed by the fitted atom equivalents (UMA-m: −7.14, −3.36, −1.27, −2.26,
  −0.40 kcal/mol per atom of H, C, N, O, F before; −0.18, +0.26, +1.74, +0.35, +1.53 after). A non-additive remainder with a standard
  deviation of 1.4 kcal/mol stayed in every cross-validated value, and the raw atomisation route was meaningless.
* Fixed in `dHf_from_record` (`run_thermo_protocol.py`) and in `analysis/postprocess_runs.py`. `dHf_from_record(..., zpve_twice=True)`
  reproduces the numbers of release 1.0, and `evaluate_models.py` reports them next to the corrected ones.
* The raw records did not have to be recomputed: they store the electronic energy, the ZPVE, the thermal terms and all wavenumbers.
  The derived fields `dHf298_raw`, `D0`, `dHf0` and `error_raw` inside `raw_results/*.jsonl` are those of the old protocol and are
  ignored; the analysis recomputes everything from the primary quantities.
* Effect on identical molecules and references (u95 = 2 RMSD / MAD, kcal/mol, cross-validated atom equivalents):
  UMA-m, all 7.76 / 2.30 → 7.61 / 2.15; UMA-m, ATcT tier 3.89 / 1.50 → 3.01 / 1.04; AIMNet2, ATcT tier 5.06 / 2.02 → 3.20 / 1.16;
  MACE-OFF23 medium, all 8.43 / 2.62 → 8.08 / 2.26; Egret-1e, all 14.68 / 4.98 → 9.27 / 3.06; ANI-2x, all 28.49 / 5.79 → 28.91 / 6.09;
  GFN2-xTB, all 23.09 / 7.43 → 23.98 / 7.79.

### Benchmark version 1.2

* `hf298_benchmark.csv` replaces `benchmark_verified.csv` (same identifiers). It records every compiled value with its column, and the
  benchmark is no longer called verified.
* ATcT values of the Thermochemical Network 1.228 (was 1.222), assigned by structure (standard and fixed-hydrogen InChIKey) instead of by
  name and formula: 193 molecules assigned, 188 evaluated (was 180 and 177).
* The forty largest contradictions were re-examined against primary sources and classified by evidence (`build/reference_curation.csv`):
  4 values replaced, 4 entries removed, 1 value confirmed, 9 challenged by group additivity only, 22 unresolved.
* Evaluation set: 1567 molecules (was 1570).

### New analyses

* 95 % uncertainty u95 = 2 RMSD as the primary measure; MAD, MSD and P95 as secondary measures; family-level bootstrap.
* ωB97M-V/def2-TZVPD single points for 521 molecules and optimisations with frequencies for 116 (`raw_results/dft_wb97mv_def2tzvpd/`,
  `analysis/analysis_dft.py`).
* Raw atomisation route, bond-separation route, shared and potential-specific error, ATcT minus compilation, variants of the fit of the
  atom equivalents, RRHO variants, enthalpy increments against ATcT, training-set membership relative to GFN2-xTB.
* `run_thermo_protocol.py` writes `<model>_environment.json` (package versions, device, settings, seeds).
* `docs/SOFTWARE_VERSIONS.md`: package versions of the runs of October 2026, reconstructed from the dates of the runs and the release history
  of PyPI (`docs/software_versions_pypi.json`), and the recorded versions of the density functional calculations.

### Files moved

* `legacy/benchmark_v1.1_as_run.csv`: the input file of the runs of the potentials (formerly `benchmark_verified.csv`).
* `legacy/benchmark_pipeline_kaggle_v1.0.ipynb`: the Kaggle runner of release 1.0. It embeds protocol 1.0; the raw quantities it writes
  are correct, its derived enthalpies are not.

## Release 1.0 (original submission, October 2026)
