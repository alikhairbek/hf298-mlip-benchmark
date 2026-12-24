# hf298_benchmark.csv (benchmark version 1.2.1)

One row per molecule of the compilation of Bains et al. (2022) that is closed-shell, neutral, in the gas phase and contains only H, C, N, O and F (1589 rows; 1567 with `evaluate = True`).

Tiers: **A+** value of the ATcT Thermochemical Network 1.228, assigned by structure; **A** at least two compiled values within 1 kcal/mol; **B** one compiled value, or values within 2 kcal/mol; **C** values spread over more than 2 kcal/mol; **X** discordant values without a majority (not evaluated).
The spread columns measure the concordance of tabulations; they are not uncertainties.

| columns | content |
|---|---|
| `id`, `name`, `formula` | identifier used in all files (B0001 ... B1589), name and molecular formula |
| `smiles`, `smiles_original`, `inchikey` | structure evaluated (with assigned stereochemistry where the compilation gives none), structure as compiled, standard InChIKey |
| `phase`, `charge`, `multiplicity` | gas, 0 and 1 for every entry |
| `dHf_ref_kcal`, `dHf_ref_kJ`, `unc_ref_kcal` | reference value used in this work and its 95% uncertainty where the source gives one (ATcT, replaced values) |
| `tier` | provenance tier: A+ (ATcT), A, B, C, X |
| `reference_kind`, `reference_basis` | kind of the reference value (ATcT TN 1.228; replaced, with citation; compilation median) and the values on which it rests |
| `evaluate`, `exclude_reason`, `evaluate_as_compiled` | whether the entry is in the evaluation set, the reason if it is not, and whether it is in the set used for the as-compiled comparison |
| `bains_row`, `bains_name`, `bains_smiles` | row, name and SMILES string of the entry in the spreadsheet of Bains et al. (sheet Measured Enthalpy, version 2.7) |
| `bains_values_kJ`, `value_columns`, `sources` | every compiled value with the column from which it was read, and the sources to which the columns belong |
| `n_values`, `n_sources`, `n_values_concordant`, `outlier_columns` | number of compiled values and of distinct sources, number of values within 2 kcal mol⁻¹ of the median, and the columns set aside |
| `dHf_compilation_kcal`, `dHf_compilation_kJ` | median of the concordant compiled values |
| `spread_kcal`, `spread_robust_kcal`, `unc_proxy_kcal` | full range of all compiled values and of the concordant ones; a measure of concordance, not an uncertainty |
| `tier_compilation`, `source_kind_single`, `compilation_ATcT_kJ` | tier that the compiled values alone would give, kind of source of a single value, and the value in the ATcT column of the compilation |
| `atct_species`, `atct_formula`, `atct_state`, `atct_id`, `atct_species_number`, `atct_smiles`, `atct_version` | species of the ATcT Thermochemical Network 1.228 assigned by structure: name, formula, state label, ATcT identifier, running number, SMILES string as published by ATcT, network version |
| `atct_dHf298_kJ`, `atct_unc_kJ`, `atct_dHf0_kJ`, `atct_dHf298_kcal`, `atct_unc_kcal` | ATcT enthalpy of formation at 298.15 K with its 95% uncertainty, and at 0 K |
| `atct_assignment`, `compilation_minus_ATcT_kcal` | how the ATcT species was assigned (identical standard and fixed-hydrogen InChIKey, or by hand) and the difference between the compiled and the ATcT value |
| `curation_action`, `curation_category`, `curation_basis`, `curation_source` | for the entries examined individually: action (replace, exclude, keep), category of evidence (i, ii, iii, confirmed, structure), its basis and the source |
| `n_diastereomers`, `stereo_assumed` | number of diastereomers enumerated and whether the configuration was assigned by MMFF94 energy |
| `n_heavy`, `n_rot`, `n_rings`, `n_arom_rings`, `n_H`, `n_C`, `n_N`, `n_O`, `n_F`, `stratum`, `charge_class` | numbers of non-hydrogen atoms, rotatable bonds, rings, aromatic rings and atoms of each element; size stratum; class of formal charges |
| `in_qm9`, `in_spice_v1_inputs` | identity of the connectivity layer of the InChIKey with a molecule of QM9 or with a molecule from which SPICE 1 was generated |
| `has_model_runs`, `bains_filter_flag` | whether the potentials were run for the entry; flag of the compilation for values that its authors regard as doubtful |
| `dHf_exp_kcal`, `dHf_exp_kJ`, `unc_kcal`, `value_source` | copies of the reference columns under the names used by the protocol script |

Values are in kcal/mol unless the column name ends in `_kJ` (kJ/mol). 1 kcal = 4.184 kJ.

Entries not evaluated (22): four elemental reference states, one multi-fragment entry, four tier-X entries, one entry with an ATcT value that was not computed ((Z)-diazene, B0006: its two compiled values are discordant, so that it was in tier X when the potentials were run), eight entries whose structure and value do not correspond or whose structure is ambiguous, and four entries whose compiled value is shown to be wrong by independent or documentary evidence and for which no measured value exists (`exclude_reason`, `curation_*`).

## Notes on individual structures (release 1.2.1)

The runs of the potentials were made with the SMILES strings of `legacy/benchmark_v1.1_as_run.csv`. An audit of all converged
structures (`analysis/geometry_audit.py`) found two strings of the compilation that do not define the configuration:

* **B0970, 2,3-dimethylbicyclo[2.2.1]heptane.** The compiled string, `CC1C(C)[C@H]2CC[C@H]1C2`, carries bridgehead descriptors that
  cannot be realised in this ring system (RDKit embeds it only without enforcing them) and leaves the positions of the methyl groups
  open. All ten methods converged to the trans isomer (one methyl group exo, one endo), which has the lowest MMFF94 energy of the
  three diastereomers. From release 1.2.1 on `smiles` gives this isomer; `smiles_original` keeps the compiled string. `stereo_assumed`
  is unchanged (False): the column marks the entries whose configuration was assigned by the enumeration of `build/build_benchmark.py`.
* **B0055, formimidic acid.** The string `N=CO` leaves the configuration of the C=N–H group open, and SMILES can fix it only with an
  explicit hydrogen atom (`[H]/N=C/O`), which programs that count the neighbours of an atom treat differently; `smiles` is therefore
  unchanged. The benchmark structure is the E isomer, the conformer of lowest enthalpy in ATcT TN 1.228 (state label anti-syn); the
  reference value is that of the equilibrium mixture. Start a calculation from `[H]/N=C/O`: the conformer generator of RDKit returns
  the E or the Z isomer for `N=CO`, depending on the release. Nine of the ten runs of the paper hold the E isomer; the run of
  Egret-1 holds the Z isomer.
