#!/usr/bin/env bash
# Regenerates every table and figure of the paper from raw_results/ (a few minutes on a laptop; no GPU, no network).
set -e
cd "$(dirname "$0")"
python3 postprocess_runs.py      # thermochemistry of every record with protocol 1.2          -> output/<model>_merged.csv
python3 families.py              # functional-group families for the family-level bootstrap -> output/families.csv
python3 evaluate_models.py       # cross-validated atom equivalents, u95/MAD/MSD, intervals   -> output/eval/
python3 analysis_reference.py    # ATcT minus compilation, fit variants, shared/specific error
python3 analysis_protocol.py     # RRHO variants, increments against ATcT, bond separation, size drift
python3 analysis_training.py     # training-set membership
python3 analysis_extra.py        # contradicted values, flow of entries, averages, vibrational consistency
python3 analysis_dft.py          # wB97M-V/def2-TZVPD against UMA-m and ATcT
python3 make_tables.py           # Tables 1-6 and S-tables                                    -> output/tables/
python3 make_figures.py          # Figures 1-7 (PNG 600 dpi + PDF)                            -> output/figures/
python3 make_toc.py              # table-of-contents graphic
python3 geometry_audit.py        # constitution and configuration of every converged structure  -> Tables S27 and S28
echo "done: tables in analysis/output/tables/, figures in analysis/output/figures/"
