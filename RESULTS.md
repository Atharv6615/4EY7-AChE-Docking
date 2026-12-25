# RESULTS

# Results

All scores are [AutoDock Vina](https://github.com/forlilab/AutoDock-Vina) predictions in kcal/mol. They are not experimental binding measurements.

## Settings

Receptor: chain A of 4EY7, `receptor.pdbqt`. Scoring function: vina. Box centre (-14.23, -43.79, 27.57) Å, box size 20 × 20 × 20 Å, grid spacing 0.375 Å. Exhaustiveness 16, 9 modes, seed 42. These settings are recorded in `conf.txt`, which was used for all five runs, and they match the Vina logs of the other four ligands.

## Best pose per ligand

| Rank | Ligand | Best score | Worst of 9 poses | Active torsions |
| --- | --- | --- | --- | --- |
| 1 | Donepezil (E20) | -12.214 | -9.674 | 8 |
| 2 | Huperzine A (HUP) | -9.862 | -7.841 | 3 |
| 3 | Galantamine (GNT) | -9.648 | -6.723 | 4 |
| 4 | Tacrine (THA) | -8.772 | -8.217 | 1 |
| 5 | Rivastigmine (RIV) | -8.083 | -7.202 | 10 |

All nine poses were produced for every ligand. The full list of 45 poses, with RMSD bounds relative to pose 1, is in `results/tables/results_table.csv`.

## Reading the scores

Donepezil scored 2.352 kcal/mol lower than the next ligand. The receptor structure came from a crystal containing donepezil, which usually favours that ligand when it is redocked. Huperzine A and galantamine differ by only 0.214 kcal/mol, which is smaller than the usual error of a docking score, so their order should not be treated as meaningful. Tacrine had the narrowest spread across its nine poses (0.555 kcal/mol) and rivastigmine the most rotatable bonds (10).

## Figures

| File | What it shows |
| --- | --- |
| `01_E20_3d_pose_ChimeraX` | Donepezil (E20) Pose 1 inside the 4EY7 active-site gorge, rendered in UCSF ChimeraX with the `PHE295` hydrogen bond labelled |
| `02_THA_3d_pose_ChimeraX` | Tacrine (THA) Pose 1 inside the 4EY7 active-site gorge, rendered in UCSF ChimeraX with the `2.304 Å` hydrogen bond to `TYR124` |
| `03_HUP_3d_pose_ChimeraX` | Huperzine A (HUP) Pose 1 inside the 4EY7 active-site gorge, rendered in UCSF ChimeraX |
| `04_GNT_3d_pose_ChimeraX` | Galantamine (GNT) Pose 1 inside the 4EY7 active-site gorge, rendered in UCSF ChimeraX |
| `05_RIV_3d_pose_ChimeraX` | Rivastigmine (RIV) Pose 1 inside the 4EY7 active-site gorge, rendered in UCSF ChimeraX |
| `07_all_2d_interactions_DiscoveryStudio` | Combined 2D protein–ligand interaction panel for all five docked ligands, exported from BIOVIA Discovery Studio Visualizer 2025 |
| `affinity_comparison` | **Figure 1** — Best score for each ligand (bar chart made with `plot_scores.py`) |
| `all_ligands` | The five docked ligands in the binding site of chain A, viewed in PyMOL, with distances labelled in Å |
| `fig2_affinity_vs_pose_rank` | Score against pose rank for each ligand |
| `fig3_affinity_heatmap` | Scores across ligands and pose ranks |
| `fig4_rmsd_bounds` | Lower and upper RMSD bounds of poses 1 to 9 relative to pose 1, one panel per ligand |
| `fig5_grid_box_schematic` | Top, front and side views of the search box, the receptor Cα atoms and the centroid of each ligand’s pose 1 |

The images are in `figures/png/` (figures 2 to 5 also in `figures/svg/`).

### Figure 1 — Best score per ligand

![Horizontal bar chart comparing the best AutoDock Vina predicted binding score (kcal/mol) for each of the five docked ligands against human AChE (PDB 4EY7)](figures/png/affinity_comparison.png)

*Figure 1.* Predicted pose 1 binding affinities (kcal/mol) returned by AutoDock Vina for the five docked ligands against human acetylcholinesterase (PDB 4EY7, chain A), sorted from most negative to least negative (`Human AChE (4EY7) docking panel`, generated with `plot_scores.py`). Values are computational predictions, not experimental binding measurements.

### Figure 2 — Predicted affinity versus pose rank

![Line plot of AutoDock Vina predicted binding affinity in kcal/mol across docking pose ranks 1 to 9 for each of the five ligands](figures/png/fig2_affinity_vs_pose_rank.png)

*Figure 2.* AutoDock Vina predicted binding affinities (kcal/mol) plotted across docking pose ranks 1 to 9 for Donepezil (E20), Huperzine A (HUP), Galantamine (GNT), Tacrine (THA) and Rivastigmine (RIV). Vertical axis spans -13.5 to 0.0 kcal/mol.

### Figure 3 — Predicted affinity heatmap

![Heatmap of AutoDock Vina predicted binding affinities in kcal/mol across the five ligands and nine docking pose ranks](figures/png/fig3_affinity_heatmap.png)

*Figure 3.* Heatmap showing all 45 AutoDock Vina predicted binding affinities (kcal/mol) across the five ligands (rows) and pose ranks 1 to 9 (columns), annotated to three decimal places on a scale anchored from -13.0 to 0.0 kcal/mol.

### Figure 4 — RMSD bounds relative to pose 1

![Multi-panel plot of AutoDock Vina RMSD lower and upper bounds in Ångströms relative to pose 1 across pose ranks 1 to 9 for each ligand](figures/png/fig4_rmsd_bounds.png)

*Figure 4.* Lower bound (l.b., solid line) and upper bound (u.b., dashed line) RMSD values (Å) relative to pose 1 across poses 1 to 9 for each ligand, with shaded intervals between the two bounds. Shared vertical axis spans 0.0 to 13.0 Å.

### Figure 5 — Grid box schematic and pose 1 centroids

![Three orthographic projections (XY, XZ, YZ) showing the 20 × 20 × 20 Å AutoDock Vina search box centred at (-14.23, -43.79, 27.57) Å, receptor Cα atoms, and pose 1 centroids of the five docked ligands](figures/png/fig5_grid_box_schematic.png)

*Figure 5.* Orthographic projections (XY, XZ, YZ) of the 20 × 20 × 20 Å AutoDock Vina search box centred at (-14.23, -43.79, 27.57) Å, shown alongside the receptor Cα atoms (chain A) and the geometric centroids of each ligand’s pose 1.

## Limitations

During receptor preparation, the receptor was held rigid, stripped of water, and Chain B was removed to prevent steric interference with the binding pocket. The active-site grid-box coordinates were determined using the co-crystallized donepezil (E20) ligand. Donepezil (E20) was first redocked and then docked again, whereas the remaining four ligands (HUP, GNT, THA, and RIV) were evaluated in single docking runs with a single seed (42). No experimental binding data are included. Accordingly, minor score differences—such as the 0.214 kcal/mol gap between huperzine A and galantamine—fall within the typical margin of error of docking calculations and should be interpreted with caution.

## AI assistance

[Antigravity](https://antigravity.google/) was used to produce figures 2 to 5 in this file (`fig2_affinity_vs_pose_rank.png`, `fig3_affinity_heatmap.png`, `fig4_rmsd_bounds.png`, and `fig5_grid_box_schematic.png`) from prompts I wrote. Figure 1 (`affinity_comparison.png`) is my own work.
