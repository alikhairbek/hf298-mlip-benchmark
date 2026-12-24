# hf298-mlip-benchmark

Data, protocol, raw results and analysis for

> A. A. Khairbek, A. Y. A. Alzahrani, M. Alkafafy, S. F. Mahmoud, R. Thomas. *Pretrained Machine-Learning Potentials as Thermochemistry
> Engines: A Provenance-Graded Benchmark of Gas-Phase Enthalpies of Formation*, J. Phys. Chem. A (revised manuscript jp-2026-07673y).

Gas-phase ΔfH°(298.15 K) of 1567 closed-shell H/C/N/O/F molecules with the provenance of every reference value, a rigid-rotor
harmonic-oscillator (RRHO) protocol for pretrained machine-learning potentials, the raw per-molecule records of nine potentials and GFN2-xTB,
ωB97M-V/def2-TZVPD calculations for 521 molecules, and the scripts that regenerate every table and figure of the paper.
**Release 1.2.1** (benchmark version 1.2.1, protocol version 1.2). See `CHANGELOG.md` for what changed since release 1.0, including the
correction of a double counting of the zero-point energy (release 1.2) and the audit of the converged structures (release 1.2.1).

## Layout

```
hf298_benchmark.csv        the benchmark: 1589 molecules, 1567 evaluated; one row per molecule (columns: benchmark_README.md)
folds.csv                  fixed assignment of the molecules to the ten cross-validation folds
run_thermo_protocol.py     the protocol: conformers -> optimisation with the potential -> harmonic frequencies -> RRHO -> atomisation route
raw_results/<method>.jsonl raw records of the ten methods (energies, zero-point energy, thermal terms, wavenumbers, geometry, timing)
raw_results/dft_wb97mv_def2tzvpd/   single points (521 molecules + atoms), optimisations and frequencies (116 molecules), settings
dft/                       notebook and script used for the density functional calculations (GPU4PySCF / PySCF)
analysis/                  evaluation, tables, figures (run_all.sh); output is written to analysis/output/
build/                     construction of the benchmark from the Bains et al. spreadsheet and the ATcT page; reference_curation.csv
docs/                      primary sources read for the forty largest contradictions; software versions (SOFTWARE_VERSIONS.md)
legacy/                    files of release 1.0 kept for the record (see CHANGELOG.md)
```

## Reproduce the paper

```bash
pip install -r requirements.txt        # numpy, pandas, matplotlib, pillow, rdkit, ase (CPU only)
bash analysis/run_all.sh               # a few minutes; no GPU and no network access needed
```

| script | what it does |
|---|---|
| `postprocess_runs.py` | enthalpies of formation of every raw record with protocol 1.2 (50 cm⁻¹ floor, imaginary modes by absolute value, RRHO [H(298.15 K) − H(0 K)], atomisation route) |
| `families.py` | functional-group families used for the family-level bootstrap |
| `evaluate_models.py` | five atom equivalents by 10-fold cross-validation; u95 = 2 RMSD, MAD, MSD, P95 with bootstrap intervals; paired comparisons; subsets; raw route |
| `analysis_reference.py` | ATcT minus compilation (element offsets and residuals), variants of the atom-equivalent fit, shared and potential-specific error by tier |
| `analysis_protocol.py` | RRHO variants, enthalpy increments against ATcT, conformer terms, bond-separation route, drift with size |
| `analysis_training.py` | training-set membership (QM9, SPICE input molecules), stratified and relative to GFN2-xTB |
| `analysis_extra.py` | values contradicted by all model lineages, flow of entries, averages of potentials, consistency of the vibrational terms |
| `analysis_dft.py` | ωB97M-V/def2-TZVPD against UMA-m and against ATcT; full protocol with the functional |
| `make_tables.py`, `make_figures.py`, `make_toc.py` | Tables 1–6 and S-tables (`output/tables/`), Figures 1–7 and the TOC graphic (`output/figures/`) |
| `geometry_audit.py` | constitution and configuration of every converged structure compared with the benchmark structure (Tables S27 and S28) |

Every number in the paper is written by `make_tables.py` or printed into `analysis/output/logs/`. The file names in `output/tables/`
carry the working numbers of the script; the numbers of the Supporting Information follow the order of citation in the paper
(`tableS27_geometry_audit.csv` and `tableS28_geometry_flagged.csv` carry the numbers of the Supporting Information).

## Run the protocol for another potential

```bash
python run_thermo_protocol.py --model uma-s --input hf298_benchmark.csv --out results/      # needs a GPU; UMA needs a Hugging Face token
```

Models: `uma-s`, `uma-m`, `aimnet2`, `mace-off23-small`, `mace-off23-medium`, `egret-1`, `egret-1e`, `ani-1ccx`, `ani-2x`, `xtb-gfn2`, or
`mace:<path or URL>` for any MACE checkpoint. From protocol version 1.2 on, the script writes `<model>_environment.json` (versions of all
packages, device, settings, random seeds) next to the results. The runs of the paper (completed between 1 and 14 October 2026, Kaggle, NVIDIA Tesla T4) installed the
packages without fixed versions and did not print them; the versions were reconstructed from the dates of the runs and the release history
of PyPI (`docs/SOFTWARE_VERSIONS.md`; Table S5 of the paper). The checkpoints are identified in Table S4 of the paper.

Protocol in one line: RDKit ETKDGv3 conformers (10 + 4 per rotatable bond, at most 50; seed 42) → MMFF94 → the five lowest optimised with
the potential (ASE L-BFGS, 0.01 eV/Å) → finite-difference Hessian (0.01 Å) → up to two re-optimisations after an imaginary mode → RRHO
with a 50 cm⁻¹ floor → TAE0 = Σ n E(atom) − E(M) − ZPVE; ΔfH°(0 K) = Σ n ΔfH°(atom, 0 K) − TAE0;
ΔfH°(298.15 K) = ΔfH°(0 K) + [H(298.15 K) − H(0 K)](M) − Σ n [H(298.15 K) − H(0 K)](element). Atom equivalents are fitted afterwards, by
cross-validation, in `analysis/evaluate_models.py`.

## Reference data

`hf298_benchmark.csv` records, for every molecule, the row, name and SMILES of the Bains et al. spreadsheet, every compiled value with its
column, the ATcT species assigned by structure (TN 1.228; ATcT ID, state label, value, 95 % uncertainty), the value used and its kind, the
provenance tier (A+ = ATcT, A, B, C, X) and, for the entries examined individually, the action taken with its evidence and source.
`build/build_v12.py` rebuilds the file from `build/structures_v1.csv`, the spreadsheet of Bains et al. (Zenodo, 10.5281/zenodo.4661783; not
redistributed here), `build/atct_tn1228_*.csv` (parsed from the ATcT page of 26 July 2026) and `build/reference_curation.csv`;
`build/patch_v1_2_1.py` then applies the three documented changes of release 1.2.1.

## Citation and licence

Please cite the paper and the archived release of this repository (DOI in `CITATION.cff`). Code: MIT licence. `hf298_benchmark.csv`
contains values of the compilation of Bains et al. (2022), which is distributed under a Creative Commons Attribution-ShareAlike licence, and
is released under CC BY-SA 4.0. ATcT values: B. Ruscic and D. H. Bross, Active Thermochemical Tables (ATcT) values based on ver. 1.228 of
the Thermochemical Network, Argonne National Laboratory (2026), ATcT.anl.gov.
