# Figures Documentation (`figures/`)

All figures were generated solely from verified data files in this workspace using `scripts/generate_figures.py` and exported in both **300 dpi PNG** (`figures/png/`) and **SVG** (`figures/svg/`).

All predicted binding affinities are **computational scoring-function outputs from AutoDock Vina**, not experimental binding data. No figure claims biological activity or specific binding interactions.

---

## Python Library Audit

| Library | Status | Version | Impact on Figures |
| --- | --- | --- | --- |
| `matplotlib` | Installed | `3.11.2` | Used for Figures 1–5 (including heatmap) |
| `pandas` | Installed | `3.1.2` | Used for reading CSV data |
| `numpy` | Installed | `2.5.5` | Used for coordinate arrays and grids |
| `scipy` | Installed | `1.18.1` | Available (not required for current figures) |
| `seaborn` | Not installed | — | Heatmap (Figure 3) rendered directly with `matplotlib` |
| `RDKit` | Not installed | — | 2D ligand structure figure skipped (see Skipped Figures below) |

---

## Consistent Visual Standards

- **Palette:** Color-blind-safe Okabe-Ito palette applied identically across all ligand-specific figures and the PyMOL script:
  - `Donepezil (E20)`: `#0072B2` (blue)
  - `Huperzine A (HUP)`: `#E69F00` (orange)
  - `Galantamine (GNT)`: `#009E73` (bluish green)
  - `Tacrine (THA)`: `#CC79A7` (reddish purple)
  - `Rivastigmine (RIV)`: `#D55E00` (vermilion)
- **Canonical ligand names:** Identical across every figure, CSV table, and Markdown report.
- **Axis scaling:** Affinity axes anchored at `0.0 kcal/mol`; RMSD axes anchored at `0.0 Å`; grid box projections rendered with equal axis aspect ratios (`1:1`).
- **Resolution & formats:** `300 dpi` raster PNG and vector SVG (`svg.fonttype = 'none'`).

---

## Generated Figures & Scripts

### Figure 1 — Best-Ranked Predicted Binding Affinity per Ligand
- **Files:** `figures/png/fig1_best_affinity_bar.png` (300 dpi), `figures/svg/fig1_best_affinity_bar.svg`
- **Source data:** `results/tables/results_table.csv` (Pose 1 rows, extracted from `results/docking_outputs/E20_out.pdbqt`, `results/docking_outputs/ligand_HUP.pdbqt`, `results/docking_outputs/ligand_GNT.pdbqt`, `results/docking_outputs/ligand_THA.pdbqt`, `results/docking_outputs/ligand_RIV.pdbqt`)
- **What it shows:** Horizontal bar chart comparing the Pose 1 (most negative) AutoDock Vina score for each of the five ligands, sorted from most negative (`Donepezil (E20)`) at the top to least negative (`Rivastigmine (RIV)`) at the bottom, with exact values annotated to three decimal places.
- **Caption:** Predicted Pose 1 binding affinities (kcal/mol) returned by AutoDock Vina for five ligands docked against human acetylcholinesterase (PDB: `4EY7`, Chain A). Horizontal bars extend leftward from `0.0 kcal/mol` without axis truncation. Exact scores are printed adjacent to each bar. Values represent computational scoring-function predictions rather than experimental measurements.

### Figure 2 — Predicted Binding Affinity Across Pose Ranks 1–9
- **Files:** `figures/png/fig2_affinity_vs_pose_rank.png` (300 dpi), `figures/svg/fig2_affinity_vs_pose_rank.svg`
- **Source data:** `results/tables/results_table.csv` (all 45 poses)
- **What it shows:** Multi-series line chart plotting AutoDock Vina predicted binding affinity (kcal/mol) against pose rank (modes 1 through 9) for all five ligands, with distinct markers and colors.
- **Caption:** AutoDock Vina predicted binding affinities (kcal/mol) plotted as a function of docking pose rank (1–9) for `Donepezil (E20)`, `Huperzine A (HUP)`, `Galantamine (GNT)`, `Tacrine (THA)`, and `Rivastigmine (RIV)` against `4EY7` Chain A. The vertical axis spans `-13.5` to `0.0 kcal/mol`.

### Figure 3 — Predicted Binding Affinity Heatmap
- **Files:** `figures/png/fig3_affinity_heatmap.png` (300 dpi), `figures/svg/fig3_affinity_heatmap.svg`
- **Source data:** `results/tables/results_table.csv` (all 45 poses)
- **What it shows:** Annotated matrix heatmap of predicted binding affinity (kcal/mol) across the five ligands (rows, sorted by Pose 1 score) and pose ranks 1–9 (columns), rendered with the perceptually uniform, color-blind-safe `viridis` colormap anchored from `-13.0` to `0.0 kcal/mol`.
- **Caption:** Heatmap displaying all 45 AutoDock Vina predicted binding affinities (kcal/mol) across five ligands (rows) and nine ranked poses (columns). Each cell is annotated with its exact score to three decimal places. The color scale spans `-13.0` to `0.0 kcal/mol`. Rendered with `matplotlib` because `seaborn` is not installed.

### Figure 4 — RMSD Lower and Upper Bounds Relative to Pose 1
- **Files:** `figures/png/fig4_rmsd_bounds.png` (300 dpi), `figures/svg/fig4_rmsd_bounds.svg`
- **Source data:** `results/tables/results_table.csv` (`rmsd_lb_angstrom`, `rmsd_ub_angstrom`)
- **What it shows:** Five-panel small-multiples figure (plus dedicated legend panel) plotting AutoDock Vina RMSD lower bound (`rmsd l.b.`, solid line, circles) and upper bound (`rmsd u.b.`, dashed line, squares) relative to Pose 1 (Å) for poses 1–9, with shaded intervals between the two bounds on a shared `0.0–13.0 Å` vertical axis.
- **Caption:** AutoDock Vina RMSD lower bound (l.b.) and upper bound (u.b.) values (Å) measured relative to Pose 1 across docking modes 1–9 for each ligand. Shaded bands indicate the span between lower and upper bounds. All Pose 1 values equal `0.000 Å` by definition. Panels share identical axes anchored at `0.0 Å`.

### Figure 5 — AutoDock Vina Grid Box Schematic & Pose 1 Centroids
- **Files:** `figures/png/fig5_grid_box_schematic.png` (300 dpi), `figures/svg/fig5_grid_box_schematic.svg`
- **Source data:** `data/config/conf.txt` (grid box center and size), `data/receptor/receptor.pdbqt` (`CA` atomic coordinates), and Pose 1 coordinates from `results/docking_outputs/E20_out.pdbqt`, `results/docking_outputs/ligand_HUP.pdbqt`, `results/docking_outputs/ligand_GNT.pdbqt`, `results/docking_outputs/ligand_THA.pdbqt`, `results/docking_outputs/ligand_RIV.pdbqt`
- **What it shows:** Three orthographic projections (`XY`, `XZ`, `YZ`) displaying the exact `20 × 20 × 20 Å` search box centered at `(-14.23, -43.79, 27.57) Å`, overlaid on the `Cα` atom coordinates of `receptor.pdbqt` (Chain A) and the geometric centroids of each ligand's Pose 1 structure.
- **Caption:** Orthographic projections (`XY`, `XZ`, `YZ`) of the AutoDock Vina docking grid box defined in `conf.txt` (center: `X = -14.23 Å`, `Y = -43.79 Å`, `Z = 27.57 Å`; dimensions: `20 × 20 × 20 Å`). Gray dots denote `Cα` atom positions of `receptor.pdbqt` (Chain A) for geometric context only; colored markers denote the unweighted geometric centroids of each ligand's Pose 1 coordinates. All panels use equal `1:1` axis scaling. No binding interactions are depicted or inferred.

### PyMOL Visualization Script (Not Executed)
- **File:** `scripts/visualize_docking.pml`
- **Source data:** `data/receptor/receptor.pdbqt`, `data/config/conf.txt` grid box coordinates, and Pose 1 (`state = 1`) from `results/docking_outputs/E20_out.pdbqt`, `results/docking_outputs/ligand_HUP.pdbqt`, `results/docking_outputs/ligand_GNT.pdbqt`, `results/docking_outputs/ligand_THA.pdbqt`, `results/docking_outputs/ligand_RIV.pdbqt`
- **What it does:** Loads the prepared receptor (neutral light gray cartoon), draws the exact `20 × 20 × 20 Å` grid box wireframe centered at `(-14.23, -43.79, 27.57) Å` using PyMOL CGO lines, marks the center with a black pseudoatom, and displays Pose 1 of each ligand as sticks colored with the Okabe-Ito palette.
- **Note:** Written for manual execution in PyMOL by the user; **not executed** during this workflow. Does not compute or claim any binding interactions (no polar-contact or hydrogen-bond commands included).

---

## Skipped Figures

| Requested Figure | Status | Reason |
| --- | --- | --- |
| **2D Ligand Structures (Phase 3.2f)** | **Skipped** | `RDKit` is not installed in the local Python environment (`Python 3.14.6`), and package installation is prohibited. |

*Note on Phase 3.2c (Heatmap):* `seaborn` is not installed; however, Figure 3 was generated cleanly using `matplotlib` directly with the color-blind-safe `viridis` colormap.

---

## Supporting Scripts & Data Directory

- `scripts/extract_results.py` — parses output PDBQTs, cross-checks UTF-16 LE logs and `run_log.csv`, writes CSV tables in `results/tables/`.
- `scripts/generate_figures.py` — generates Figures 1–5 in PNG (300 dpi) and SVG.
- `scripts/visualize_docking.pml` — PyMOL script (not executed).
- `results/tables/results_table.csv` — all 45 poses in tidy long format.
- `results/tables/best_poses_summary.csv` — ranked 5-ligand Pose 1 summary table.
