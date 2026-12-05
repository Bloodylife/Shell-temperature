Shell temperature as a screening criterion for multilayer furnace linings under steady and cyclic heating
Thermal Science and Engineering Progress
Md. Shakil Ahamed, Sharif Manzerul Karim and Naimur Rahman
Department of Ceramic & Metallurgical Engineering, RUET, Rajshahi 6204, Bangladesh
Correspondence: shakil.sujon2023@gmail.com

COMSOL Multiphysics 6.3.0.290, Windows x64. Two stationary models and six 62640 s transient models. CSVs are numerical results. Use the Python-to-COMSOL comparison and cycle/joint summary CSVs first. For a source archive with the COMSOL subfolder extracted on Windows, open PowerShell in that subfolder and run:
.\Run_Furnace.ps1 -CaseName JM23_steady -ComsolRoot 'D:\COMSOL63\Multiphysics'
Use your actual licensed installation path. The script generates an isolated output folder and the selected solved MPH, table files, and solver log. The Java source embeds all property and schedule tables. The 2D heat, solid mechanics and interior contact features must be available. In cycle filenames, fine means a finer mesh; 60s means the finer time-step cap. Split is the bonded two-brick control. Joint is an initially closed frictionless seam, prescribed constant thermal conductance, no infiltration. Central dt is 120 s. For Figure 4 run python figure4.py from the COMSOL directory with NumPy and Matplotlib installed. Coordinates x and y measure depth from the hot face and height from the lower restraint in mm.

The seam files report displacement differences across the seam, sampled 10 nm above and below it. Negative apparent gap can include penalty penetration. The compressive_normal_stress column is minus the adjacent bulk yy stress; it is not the contact algorithm's pressure output. The two fixed local stress points are (97,49) and (97,25) mm. The near point is 1 mm from each coordinate of the tip. Steady model stress columns in the generic probe table are placeholders and do not represent a structural analysis. The domain stress maximum is sensitive to point sampling and, at a joint, mesh resolution. Python central peaks use cell centres. The native COMSOL solution files are supplied to the authors separately; the journal supplement contains inputs, source, tabulated outputs and logs to regenerate them.

Direct contact outputs: JM23_cycle_joint_solid_ic_Tn.csv contains normal contact pressure (Pa) and JM23_cycle_joint_solid_ic_gap.csv contains the native signed gap (m) at x=1, 50 and 97 mm along y=50 mm. The CSVs were extracted from the solved central joint model.
