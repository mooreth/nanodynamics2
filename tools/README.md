# ND2 preparation tools

Download [ND2_tools.zip](ND2_tools.zip) and extract the whole archive. It includes both scripts, the converted parameters and the license. If you cloned the repository, the tools also work directly with the parameter files in the repository root.

1. In SAMSON, save the full topology as large_bearing.lmp. Keep the structure open and run SAMSON2LAMMPS_jigs_v3.py in the Python Console. Choose that same export to create jigs.in. On Windows use the file picker; on Linux/macOS paste the full export path into the Python Console. If console input is unavailable, set `DATA_FILE` at the top of the script to the full path of the export and rerun. No tkinter installation is needed.
2. Open a system terminal in the directory containing nd2_prepare.py. For this example, put the exported file beside the script.
3. Run the commands below. The first preparation command checks the topology and parameter assignments. The second creates a new folder.

    python -m pip install numpy scipy

    python nd2_prepare.py large_bearing.lmp --check

    python nd2_prepare.py large_bearing.lmp

Copy the matching jigs.in and your experiment input into large_bearing_nd2. Run LAMMPS there. Include model.nd2 before jigs.in.

Use neutral, nonperiodic full-style data with complete bonds and angles. The builder assumes single bonds and nominal valences unless bond orders are supplied. Verify the chemical assignments in parameter_mapping.json. No active torsion, improper or electrostatic terms. See python nd2_prepare.py --help for options.
