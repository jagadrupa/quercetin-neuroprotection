# Quercetin in acetylcholinesterase

Start with Report.pdf. Abstract.pdf contains the summary and four-panel graphical abstract. Each figure is supplied as vector PDF, editable SVG and 420 dpi PNG. Panel letters and cropping are set in figures.py. The grey lines are a projection of nearby protein atoms connected at distances below 1.86 Å. Ligand bonds come from SDF records. Open circles show oxygen. All contact calculations use three-dimensional coordinates.

## Data

- poses/ holds 54 matched searches. modes.csv lists all ranks, summary.csv summarises the first ranks and distances.csv gives minimum distances for the 16 selected positions. The six compounds are defined in ligands.tsv. The sulfate and glucuronide are candidate structures. Mouse AChE is apo chain A from https://www.rcsb.org/structure/1J06. Human 4EY7 and the zebrafish Q9DDE3 model came from the earlier archive. reference_sites.csv retains its original index mapping. sites.csv gives the new comparison.
- sensitivity/ contains nine additional quercetin searches and their own result tables. The original electric-ray screen is separate and is not pooled with these runs.
- dynamics/ holds three 10 ps simulations per receptor starting at seed 123 of the main screen (mouse pose A). alternative/ contains three more 10 ps runs for mouse pose B from sensitivity seed 123. These are restrained local fragments with different residue selections. Only quercetin underwent dynamics. Pair each DCD with the like-named PDB. Use 0.05 ps per saved interval, including a minimised frame at zero. NPY coordinates are in nm. Each folder has averages.csv, residues.csv and trace.csv. mouse_distances.csv contains the shortest 3D heavy-atom distances in Å plotted for both poses. The energy columns are exploratory fragment calculations only.
- The archived GAFF2 ligand parameters (q.mol2 and q.frcmod) were reused after checking ligand atom order and connectivity. The original preparation used AM1-BCC. The OpenMM loader clears nonbonded entries for unused atom types in memory. Stored topologies are unchanged.

## Reproduction

Use a fresh working copy. Scripts overwrite output files. Install requirements.txt with Python 3.12. For the figures alone, use NumPy, SciPy and Matplotlib. Run python figures.py and then python report.py (ReportLab, pypdf, Georgia and Arial on macOS or Liberation fonts on Linux). Run python verify.py to check the archived docking scores, trajectories and plotted distances.

For new searches, place the AutoDock Vina 1.2.7 executable on PATH as vina. The original run used Apple Silicon. The three rigid receptors and aligned PDBs are provided. To repeat the mouse preparation use python align_mouse.py and mk_prepare_receptor.py --read_pdb mouse.pdb --default_altloc A -o mouse -p -a. The input raw.pdb is chain A ATOM records from 1J06. For a fresh main screen use an empty poses directory because screen.py skips existing PDBQT results.

    python screen.py
    python contacts.py
    python sensitivity.py
    python sensitivity_contacts.py

Run dynamics from the supplied parm7 and start.npz files. Optional topology rebuilding uses bash build.sh in each subdirectory with ACPYPE for macOS. Rerunning may give different numerical results.

    (cd dynamics && python run.py mouse fish human && OMP_NUM_THREADS=1 python metrics.py && python summarize.py)
    (cd alternative && python run.py mouse && OMP_NUM_THREADS=1 python metrics.py && python summarize.py)
    python track.py
    python verify.py
    python figures.py
    python report.py

The report and figure annotations describe the archived runs. Recheck the text and labels if regenerating the calculations.
