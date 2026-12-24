# Software versions

## Density functional calculations (recorded)

Recorded by the notebook in `raw_results/dft_wb97mv_def2tzvpd/dft_settings.json` (Kaggle, 14–15 December 2026, two NVIDIA Tesla T4):
Python 3.13.16, GPU4PySCF 1.9.3, PySCF 2.15.1, CuPy 14.2.0, ASE 3.30.0, NumPy 2.1.3.

## Runs of the potentials, October 2026 (reconstructed)

The ten runs of the paper were made on Kaggle (one NVIDIA Tesla T4) and were completed between 1 and 14 October 2026. The notebook installed its packages
with `pip install -q <package>` without version numbers, in a fresh session for every run, and did not print the installed versions.
They are therefore **reconstructed, not recorded**: a fresh `pip install` takes the newest release that the Python Package Index offers
on that day, so the version follows from the date of the run and the release history of the index
(`docs/software_versions_pypi.json`, queried on 15 December 2026).

| Package | Version | Newest release on PyPI from … to … | Used for |
|---|---|---|---|
| fairchem-core | 2.23.0 | 24 Sep 2026 – 22 Oct 2026 | UMA-s 1.1, UMA-m 1.1 |
| mace-torch | 0.3.16 (pins e3nn 0.4.4) | 10 May 2026 – 27 Oct 2026 | MACE-OFF23 small and medium, Egret-1, Egret-1e |
| torchani | 2.9.0 | 4 Sep 2026 – 13 Nov 2026 | ANI-1ccx, ANI-2x |
| aimnet | 0.2.0 | 3 May 2026 – 24 Oct 2026 | AIMNet2 |
| tblite | 0.7.0 | 13 Jul 2026 – 29 Oct 2026 | GFN2-xTB |
| ase | 3.29.0 | 21 Jun 2026 – 27 Nov 2026 | all runs |
| rdkit | 2026.03.6, then 2026.09.1 | 3 Sep 2026 – 9 Oct 2026; 9 Oct 2026 – 11 Nov 2026 | all runs (conformer generation) |

Each of the first six packages had a single newest release during the whole period, so the version does not depend on the day of the
run. RDKit changed on 9 October 2026.

What is recorded:

* Dates. The saved notebooks and result archives give the day on which each run was completed (release 1.2.1; release 1.2 gave
  the dates of four runs only): MACE-OFF23 medium 1 October, ANI-2x 2 October, AIMNet2, ANI-1ccx and MACE-OFF23 small 3 October,
  UMA-s 4 October (started on 3 October), GFN2-xTB 5 October (started on 4 October), UMA-m 6 October (started on 5 October),
  Egret-1e 8 October (first part) and 11 October (completed), Egret-1 14 October. The archived result files of the eight runs
  completed until 6 October are identical, byte for byte, to the files in `raw_results/`; the one exception is MACE-OFF23 medium,
  where derived thermal fields of 84 records differ (the first version of the notebook had no rule for wavenumbers below 50 cm⁻¹;
  `analysis/postprocess_runs.py` recomputes these terms for all runs from the stored wavenumbers).
* Python. 3.12.13 in the notebooks of 1 and 2 October, 3.13.15 in the notebooks from 3 October on (kernel information of the notebooks).
* RDKit: evidence in the records. Every record stores the number of conformers that the conformer generator returned after pruning
  (`n_conf_embedded`). For the molecules of the evaluation set this number is the same in the eight runs completed until 6 October.
  It differs from it for 572 molecules in the run of Egret-1 and for 348 molecules in the run of Egret-1e; these 348 are a subset of
  the 572 and are all among the last 708 of the 1579 records of that run (from record 872 on), and no later record of Egret-1e
  agrees with the early runs where Egret-1 does not. This is what a change of the RDKit release between 8 and 11 October produces
  (`analysis/geometry_audit.py`, last column of Table S27).
* PyTorch. The output of the UMA-m session contains the message of the installer that the image carried torchvision 0.26.0+cu128, which
  requires torch 2.11.0, and that torch 2.13.0 was installed. fairchem-core 2.23.0 requires `torch~=2.13.0`, in agreement with this
  message. The other packages accept the PyTorch of the image (mace-torch: `torch>=1.12`; torchani 2.9.0: `torch>=2.0,<=2.13`;
  aimnet 0.2.0: `torch>=2.8`), so that their sessions ran with PyTorch 2.11.0 (CUDA 12.8) where the image was the one with
  Python 3.13.15; the PyTorch of the image with Python 3.12.13 (runs of 1 and 2 October) is not known.
* NumPy and pandas were those of the Kaggle image and were not recorded.
* OPSIN (name-to-structure check, `build/audit_names_opsin.py`) is a Java command-line program; its version was not recorded.

Check of the method: for the session of the density functional calculations, whose versions were recorded, the same reconstruction gives
ASE 3.30.0, PySCF 2.15.1, GPU4PySCF 1.9.3 and CuPy 14.2.0, which are the recorded versions.

To install the reconstructed environment of a run:

```
pip install ase==3.29.0 rdkit==2026.3.6          # rdkit==2026.9.1 for runs from 9 October 2026 on
pip install fairchem-core==2.23.0                # UMA
pip install mace-torch==0.3.16                   # MACE-OFF23, Egret-1
pip install torchani==2.9.0                      # ANI
pip install aimnet==0.2.0                        # AIMNet2
pip install tblite==0.7.0                        # GFN2-xTB
```

The numerical results are determined by the checkpoints (Table S4 of the paper) far more than by these versions. From protocol
version 1.2 on, `run_thermo_protocol.py` writes `<model>_environment.json` with the versions of all packages, the device, the settings
and the random seeds next to its results.
