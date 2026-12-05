# Four-stack furnace lining study

Open **Furnace_Reference_Study.pdf** for the expanded results and linked source index. **Python_Furnace_Report.pdf** documents the earlier nominal-grade study, including cost assumptions, mesh checks, sensitivity and Pareto tradeoffs.

## Reference-backed simulation and retraining

The following commands run from this directory in a Python 3.12 environment. The numerical project uses NumPy, SciPy, scikit-learn, pandas, joblib and threadpoolctl. The model serialization uses the versions in `retrained/runtime.json`. To regenerate the earlier nominal libraries as well, run the baseline instructions below before the reference expansion.

```sh
python -m pip install -r requirements.txt
python run_reference_study.py
python predict_lining.py B JM23/board/micro 98 50 50
python predict_lining.py D JM26/micro 91 39
```

The first run starts from the included nominal results and recomputes 512 extra transient/FE cases, the 45-assembly thermal grid, ML fits, independent numerical checks, and the two JM23 candidate sensitivity studies. Use `--reuse-new-fe` to retrain from the supplied new FE results. Four worker processes are used for generating those cases. For the dated PDF, install PyMuPDF and run `python reference_report.py`. The report text and tables describe the archived run. Review them if changing inputs.

| File in retrained/ | Contents |
| --- | --- |
| reference_data.csv | 114 grade–property entries. The change column identifies 77 additions, and the URL and locator identify the source. Blank temperature means a scalar rating or property without an explicit point on a temperature curve. |
| source_index.csv | 60 unique source URLs. S01–S05 supply material data. M01–M25 are method or background references. L01–L30 are the retained literature-screen entries. |
| direct_grade_screen.csv | Exact integer-grid counts and minimum-heat-loss geometries per assembly under the defined model. `min_flux` searches all candidates, while `pass_min_flux` requires every temperature filter. Thickness lists run from the hot face to the shell; the fixed steel thickness is additional. |
| thermal_training.csv.gz and thermal_test.csv.gz | Solver targets, fixed split assignments and held-out predictions. Input dimensions are in mm. Layer 2 and 3 temperatures refer to the hot sides. |
| new_FE_cases.csv and structural_training.csv.gz | New direct FE response, deduplicated nominal B/D library, split membership, and test predictions. Each stack reserves 64 new points and the previous 30-point test set. |
| winners.csv, metrics.csv and pooled_thermal_errors.csv | Candidate tuning results, selected-model test results, counts, error units and stack-level pooled errors. Fit and tuning counts are pool sizes. The structural GP uses at most 512 geometry-spanning points from the applicable pool. |
| structural_comparison.csv and test_classification.csv | Matched old-versus-new screening-ratio RMSE, fresh FE holdout error, and false-pass/false-reject decisions. |
| lead_profiles.csv, lead_sensitivity.csv and lead_FE_scenarios.csv | Direct through-wall temperatures, one-at-a-time thermal perturbations, and conditional stress checks on the lowest-loss B and D walls. |
| models.joblib | 45 thermal models and two nominal structural models. Use predict_lining.py with the package code and recorded runtime versions. |

Grade IDs use `micro` for 1000R, `micro1200` for PANEL–1200, `board` for Superwool Plus Board and `blanket` for the 128 kg/m³ Superwool Plus Blanket. The other blanket IDs end in 64 or 96. Uniform dimensions are sampled without replacement per stack; all variations of the same geometry remain together. The binary model file contains the winner used to report test scores. Gaussian-process fitting reported a noise bound and an optimizer convergence warning; the reported errors come from the stored fits reloaded and checked on held-out cases.

The alternative-grade screen uses classification limits where continuous-use limits were unavailable. Stock sizes, installation details, hot tensile properties and calibrated restraint require separate evidence. The 16 conditional JM23 lead-wall runs are kept outside the nominal stress training set. No measured furnace-wall output was available for training or validation.

## Run from an extracted copy of this folder

The tested interpreter was Python 3.12.13. The Python packages and tested versions are recorded in stack_b/versions.txt. Create an environment, activate it, then run:

```sh
python -m pip install -r requirements.txt
python run_all.py --workers 4
```

The script prints each stage and stops on failure. full_B.py is the most expensive step; lower the worker count to reduce CPU demand. It resumes from completed blocks kept in .checkpoints. To read results only, start with thermal_summary.csv and the report. To rebuild the report from the supplied data, use python report.py. Files with a .csv.gz extension are gzip-compressed UTF-8 CSVs, readable with Python's gzip module or pandas.read_csv. Each thickness column is in mm.

## What is computed

- screen.py evaluates every 1 mm geometry satisfying the stack's dimension ranges and 200 mm total envelope, including 1.5 mm steel. The k(T) integral in each layer equals heat flux times thickness. Across each interface the temperature jump is q/500. The exterior shell temperature solves a scalar convection-radiation balance. Default exterior data are 30 °C air/surroundings, h=8 W/m²K and emissivity 0.8. Every material contact and both exposed faces have explicit positions.
- The screen checks an 80 °C shell and the applicable insulation limits (1000 °C for the selected board, blanket and provisional MICROTHERM grade screen; a 1430 °C classification check for JM26). It assumes no unverified continuous-use rating for SK36. A fails the shell requirement for every geometry, independent of SK36's service rating.
- The temperature-dependent conductivity table ends are clamped. This extrapolation and the use of mean-test-temperature conductivities as local effective properties are modelling choices. Temperature-dependent k and cp inputs used in the transient solve are in the source and property registers. Consult the referenced data-sheet revision when substituting grades.
- The transient solver uses implicit finite volumes, nonlinear iteration and separate thermal contact resistances. The structural solver uses 2D bilinear displacement elements, 2×2 Gauss integration, perfect mechanical bonding and plane strain. All bottom-edge vertical displacements and one lower corner's horizontal displacement are fixed. It evaluates the largest tensile principal stress at brick element centres across the complete heating, hold, cooling and recovery cycle. The stress-free reference is 30 °C. These are panel assumptions.
- The hot-face boundary rises from 30 to 1200 °C at 5 °C/min, holds two hours, cools at 3 °C/min, then remains at 30 °C for five hours to track delayed response. Equilibrium shell temperature and heat loss are reported separately from the finite hold.
- The screening strength ratio is the JM26 cold bending strength (1.5 MPa) divided by the simulated peak tensile principal stress. Required ratio: at least 1.5. No hot tensile-strength curve or measured in-service elastic modulus was available. The ratio does not measure cracking probability. For a case with no resolved tensile stress the ratio is left empty and flagged for another failure criterion.
- stack_b/ stores the original 150-point Python design of experiments, thermal and structural solver, held-out model comparisons, integer NSGA-II search, exhaustive surrogate predictions and uncertainty checks. The full four-stack heat-balance and direct structural searches take precedence when estimating nominal feasibility. The extra 150 targeted B points are independent of the original training set.
- structural.py evaluates additional B points and the union of a broad D sample with every D geometry passing the thermal screen. full_B.py evaluates every remaining thermally acceptable B geometry, reusing direct solves at identical dimensions. It chooses the highest nominal strength ratio from this full subset and runs refinement checks. The full search applies the strength model only where a design could qualify.
- check_models.py selects among Gaussian process, random forest and multilayer perceptron by five-fold development RMSE. Stack D holds out 30 geometries from its broad sample. XGBoost is an optional fourth family when installed; it was unavailable in the supplied run. The direct grid conclusions are independent of selecting a surrogate. Sobol indices and testing domains are documented in the report.
- tradeoffs.py computes nondominated heat-flux / example-cost designs within the temperature limits, then reruns six representative geometries with finer spatial and temporal resolution. The cost scenario is USD 1.2/kg for IFB, 4/kg for board and 15/kg for MICROTHERM. Steel, installation, shipping and waste are excluded. No price quote or installed cost is implied.
- benchmarks.py compares transient diffusion to a Fourier-series benchmark, checks plane-strain tensile stress against an analytical coupon and compares two implementations of the steady thermal calculation on 150 designs. It also exports the baseline temperature and stress fields.
- check_classification.py compares predicted and directly calculated thermal pass/fail on each B and D grid point. The grid includes training locations and complements the independent held-out metrics.
- check_restraint.py evaluates three geometries with four explicit mechanical representations. The isolated-brick variant keeps its computed thermal history and removes the mechanical action of the surrounding layers. It brackets possible behaviour without establishing an installed contact law.

## Principal data files

| File | Content |
|---|---|
| thermal_A.csv.gz through thermal_D.csv.gz | Every admissible geometry, steady wall heat flux per square metre, shell and layer hot-side temperatures, thermal pass flag |
| B_all_thermal_candidates_FE.csv | Direct transient/structural result for every B point that passes the thermal screen |
| direct_D.csv | Stress history summaries for D, including all thermally admissible D points |
| B_best_ratio_refinement.csv and refined_D.csv | Finer solves for each stack's strongest thermally qualified geometry |
| direct_B.csv and refined_B.csv | Additional targeted B sample and its selected diagnostic checks |
| thermal_only_front.csv and tradeoff_fine_checks.csv | Conditional heat/cost tradeoffs and direct checks |
| analytical_checks.csv | Numerical benchmarks. Transient error percent is relative to the 100 °C temperature step |
| baseline_profiles.csv and baseline_stress_field.csv | Through-wall transient temperature and critical-time 2D principal stress across the brick |
| mechanical_alternatives.csv and temperature_classification.csv | Mechanical restraint sensitivity and direct-versus-surrogate thermal misclassifications |
| B_targeted_scores.csv, D_model_scores.csv and D_holdout.csv | Surrogate performance against direct Python model output |
| D_sobol.csv and stack_b/sobol_indices.csv | First-order and total-order indices at two sample sizes |
| stack_b/robustness.csv, refined_B.csv and refined_D.csv | Sensitivity to conductivity, interface conductance, film and restraint/stiffness assumptions as specified in source |
| stack_b/material_register.csv and extra_materials.csv | Sourced data and engineering assumptions |
| stack_b/literature_screen.csv | 30 title/abstract-level literature screening records |

Experimental validation requires measured boundary and shell temperatures for a known panel, installation details, and grade-specific high-temperature mechanical data. Stocks, available sizes, supplier price and manufacturing tolerances also require confirmation before fabrication.
