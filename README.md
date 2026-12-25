# README

# Docking of Five Ligands against Human Acetylcholinesterase (PDB 4EY7)

This repository holds a docking study of five ligands (donepezil, huperzine A, galantamine, tacrine and rivastigmine) against chain A of human acetylcholinesterase, PDB entry 4EY7 (2.35 Å). I docked each ligand with AutoDock Vina v1.2.7 into a 20 × 20 × 20 Å box centred at (-14.23, -43.79, 27.57) Å and saved nine poses per ligand, 45 in total. The scores are predictions from Vina’s scoring function. They are not measured binding data, and this work makes no claim about biological activity.

## Choice of ligands

All five ligands have been studied against acetylcholinesterase, and together they cover a range of structures. Donepezil is the ligand in the 4EY7 crystal, so it acts as a reference. Huperzine A, galantamine and tacrine also have crystal structures with the enzyme, which allow docked and crystal positions to be compared. Rivastigmine is a carbamate, and it was included to add a structurally different, more flexible molecule (10 rotatable bonds, against 1 for tacrine). Donepezil, galantamine and rivastigmine are cholinesterase inhibitors used in Alzheimer’s disease, tacrine is an earlier drug of the same class, and huperzine A is a plant alkaloid.

## Methods

I first inspected the 4EY7 structure in [PyMOL](https://pymol.org/). I kept chain A and removed the waters, glycans and other heteroatoms before converting the structure to `receptor.pdbqt`. The protein structure was downloaded as .pdb files from [RCSB PDB](https://www.rcsb.org/) website. The ligand structures were downloaded as .sdf files from [PubChem](https://pubchem.ncbi.nlm.nih.gov/) and converted to .pdbqt with [Open Babel](https://openbabel.org/index.html), run from PowerShell. I then docked each ligand with [Autodock Vina](https://github.com/forlilab/AutoDock-Vina) also run from PowerShell, using the settings in `data/config/conf.txt` (exhaustiveness 16, 9 modes, seed 42). Afterwards I loaded the docked poses into [PyMOL](https://pymol.org/) and [UCSF ChimeraX](https://www.cgl.ucsf.edu/chimerax/) to verify binding-site localization, inspect ligand–residue contacts and interatomic distances, and check the RMSD.

## Results

Best pose (pose 1) for each ligand, from most to least negative. Scores are in kcal/mol.

| Ligand | Best score | Active torsions |
| --- | --- | --- |
| Donepezil (E20) | -12.214 | 8 |
| Huperzine A (HUP) | -9.862 | 3 |
| Galantamine (GNT) | -9.648 | 4 |
| Tacrine (THA) | -8.772 | 1 |
| Rivastigmine (RIV) | -8.083 | 10 |

Donepezil scored lowest, but 4EY7 was crystallized with donepezil, so this result is expected to favor it. All 45 poses are in `results/tables/results_table.csv`. Details and more figures are in [RESULTS.md](RESULTS.md)

Best score per ligand

![Horizontal bar chart comparing the best AutoDock Vina predicted binding score (kcal/mol) for each of the five docked ligands against human AChE (PDB 4EY7)](figures/png/affinity_comparison.png)

The five docked ligands in the binding site, viewed in PyMOL

![PyMOL structural view of the five docked ligands superimposed inside the chain A binding site of human AChE (PDB 4EY7)](figures/png/all_ligands.png)

### 3D Active-Site Poses (UCSF ChimeraX)

| Donepezil (E20) — -12.214 kcal/mol | Tacrine (THA) — -8.772 kcal/mol |
| :---: | :---: |
| ![E20 3D Pose](figures/png/01_E20_3d_pose_ChimeraX.png) | ![THA 3D Pose](figures/png/02_THA_3d_pose_ChimeraX.png) |

| Huperzine A (HUP) — -9.862 kcal/mol | Galantamine (GNT) — -9.648 kcal/mol |
| :---: | :---: |
| ![HUP 3D Pose](figures/png/03_HUP_3d_pose_ChimeraX.png) | ![GNT 3D Pose](figures/png/04_GNT_3d_pose_ChimeraX.png) |

| Rivastigmine (RIV) — -8.083 kcal/mol |
| :---: |
| ![RIV 3D Pose](figures/png/05_RIV_3d_pose_ChimeraX.png) |

### 2D Protein–Ligand Interactions (BIOVIA Discovery Studio Visualizer 2025)

![2D protein-ligand interaction panel for all five docked ligands exported from BIOVIA Discovery Studio Visualizer 2025](figures/png/07_all_2d_interactions_DiscoveryStudio.png)

## Docking runs

I downloaded AutoDock Vina and ran it from PowerShell in the project folder, one ligand at a time, with the same configuration file. With the current folder layout, the galantamine run is:

```
.\vina.exe --config data/config/conf.txt --receptor data/receptor/receptor.pdbqt --ligand data/ligands/GNT/GNT.pdbqt --out results/docking_outputs/ligand_GNT.pdbqt
```

The other four ligands use the same command with their own input and output file names.

The result tables and figures 1 to 5 are produced by the scripts in `scripts/`:

```
pip install -r requirements.txt
python scripts/extract_results.py
python scripts/generate_figures.py
```

## Layout

```
.gitignore        ignore rules (delete/, vina.exe, Python caches, OS files)
CITATION.cff      citation metadata
LICENSE           MIT License
README.md         project overview and reproduction steps
RESULTS.md        docking settings, ranked scores, figures and limitations
requirements.txt  Python packages required by scripts/*.py
data/
  config/             conf.txt
  crystal_references/ E20_crystal.sdf, GNT_crystal.mol2, HUP_crystal.mol2, THA_crystal.mol2
  ligands/            E20/, GNT/, HUP/, RIV/, THA/ input structures (.mol2/.sdf, .pdbqt)
  receptor/           4EY7.pdb, receptor.pdb, receptor.pdbqt
results/
  docking_outputs/    E20_out.pdbqt, ligand_{GNT,HUP,RIV,THA}.pdbqt
  logs/               {GNT,HUP,RIV,THA}_log.txt
  poses/              {GNT,HUP,RIV,THA}_pose1.{pdb,sdf}
  tables/             best_poses_summary.csv, results_table.csv, run_log.csv
scripts/              extract_results.py, generate_figures.py, plot_scores.py, visualize_docking.pml
figures/
  FIGURES.md          figure documentation and captions
  png/                01–05 ChimeraX 3D poses, 07 Discovery Studio 2D panel, affinity_comparison.png, all_ligands.png, fig1 to fig5 (.png)
  svg/                fig1 to fig5 (.svg)
```

## Limitations

The receptor was held rigid and stripped of water, and Chain B was removed to prevent steric interference. The active-site grid-box coordinates were determined from the co-crystallized donepezil (E20) ligand. Donepezil (E20) was first redocked and then docked again, whereas the remaining four ligands (huperzine A, galantamine, tacrine, and rivastigmine) were docked once with a single seed (42), providing no measure of repeatability for those runs. No experimental binding data are included. Minor score differences—such as the 0.214 kcal/mol gap between huperzine A and galantamine—fall within typical docking error margins and should be interpreted with caution.

## Software and AI assistance

The docking work used [PyMOL](https://pymol.org/), [UCSF ChimeraX](https://www.cgl.ucsf.edu/chimerax/), [BIOVIA Discovery Studio Visualizer 2025](https://www.3ds.com/products/biovia/discovery-studio/visualization), [Open Babel](https://openbabel.org/index.html), and [AutoDock Vina](https://github.com/forlilab/AutoDock-Vina). All docking runs, PyMOL and ChimeraX inspections, the 3D active-site pose renders (`01`–`05`), the Discovery Studio 2D interaction exports, `affinity_comparison.png`, and `all_ligands.png` are my own work. [Claude](https://claude.ai/) was used to edit and review the Markdown files and some of the Python code. [Gemini](https://gemini.google.com/) was used to find the causes of errors in code and PowerShell while I was working with the docking tools.

## Author

R. Atharv, B.Sc. (Hons) Biotechnology, 1st year, 1st semester, Shoolini University, Solan, Himachal Pradesh, India.

## License

MIT. See [LICENSE](LICENSE).

## References

- Trott O, Olson AJ. J Comput Chem. 2010. [doi:10.1002/jcc.21334](https://doi.org/10.1002/jcc.21334)
- Eberhardt J, et al. J Chem Inf Model. 2021. [doi:10.1021/acs.jcim.1c00203](https://doi.org/10.1021/acs.jcim.1c00203)
- RCSB Protein Data Bank, entry 4EY7. Primary citation [doi:10.1021/JM300871X](https://doi.org/10.1021/JM300871X) (from the file header).
