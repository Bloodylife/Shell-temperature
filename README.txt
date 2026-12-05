Computational data and models for shell and internal insulation temperatures in multilayer furnace linings
Version 1.0 | Dataset accompanying “Shell temperature as a screening criterion for multilayer furnace linings under steady and cyclic heating”

Computational study of multilayer muffle-furnace walls under sustained heating and repeated duty. Includes a 114-entry supplier-property register, solver source, grade-specific screening summaries for 4,708,548 evaluated cases, surrogate training and held-out results, COMSOL verification exports, eight-cycle histories and fixed-area stress checks. The published KS-4 castable-heating benchmark is supplied as digitized readings with source coordinates and frozen-model predictions. No physical test of the proposed JM23 or JM26 wall is included. Source code regenerates the modeled cases and figures. The commercial software is required only for rerunning the COMSOL analyses.

Supplementary dataset S1
Shell temperature as a screening criterion for multilayer furnace linings under steady and cyclic heating
Thermal Science and Engineering Progress
Md. Shakil Ahamed, Sharif Manzerul Karim and Naimur Rahman
Department of Ceramic & Metallurgical Engineering, Rajshahi University of Engineering and Technology, Rajshahi 6204, Bangladesh
Correspondence: shakil.sujon2023@gmail.com

The Furnace_Retrained_Project directory contains the archived Python solvers, the 114-entry material register with original source links, numerical checks, direct design-screen summaries, finite-element cases, surrogate splits and reported test errors. See its README.md for the baseline and updated numerical workflow. Runtime versions for the fitted models are in retrained/runtime.json.

The top-level JM23_B_cycle.csv gives the central finite-volume and plane-strain cycle for the 98/50/50 mm wall. Temperatures are in degrees Celsius, elapsed time is in seconds and maximum brick tension is in MPa. Fig1 through Fig3 are included as EPS and PNG. The top-level article_figures.py regenerates these six files and the cycle table using the archived source. With this archive extracted and the dependencies installed, run python article_figures.py from this directory. The supplied data give numerical predictions and numerical verification results.

File map
Table 1: screen.py, retrain.py and retrained/reference_data.csv
Table 2: retrained/direct_grade_screen.csv and thermal_summary.csv
Table 3: retrained/lead_FE_scenarios.csv
Table 4: retrained/pooled_thermal_errors.csv
Fig. 1: retrained/lead_profiles.csv
Fig. 2: JM23_B_cycle.csv
Fig. 3: retrained/lead_FE_scenarios.csv

Paths beginning with retrained/ and the project Python scripts are relative to Furnace_Retrained_Project.

The COMSOL directory adds independent solver results, full histories, model-generation source and Figure 4. Read COMSOL/README.txt.

Revision of 5 December 2026: see Furnace_Revision/analysis/README.md for Fig. 5, the experimental benchmark, material and dimension checks, repeated cycles, COMSOL fixed-area stresses, machine learning decision audit and laboratory protocol. All five figures and COMSOL sources/exports are included.
