# ==============================================================================
# PyMOL Visualization Script: Human AChE (4EY7, Chain A) Docking Panel
# Generated for geometric inspection ONLY (no interaction claims or calculations)
#
# Usage (from inside the Dock/ workspace root directory):
#   pymol scripts/visualize_docking.pml
# Or inside PyMOL GUI:
#   cd /path/to/your/project-folder
#   run scripts/visualize_docking.pml
#
# Exact grid box parameters from data/config/conf.txt:
#   center_x = -14.23, center_y = -43.79, center_z = 27.57  (Angstroms)
#   size_x   =  20,    size_y   =  20,    size_z   =  20     (Angstroms)
# ==============================================================================

reinitialize
bg_color white

# Load receptor (Chain A, prepared PDBQT)
load data/receptor/receptor.pdbqt, receptor
hide everything, receptor
show cartoon, receptor
color gray80, receptor
set cartoon_transparency, 0.25, receptor

# Load Pose 1 (state 1) from each AutoDock Vina docking output PDBQT
load results/docking_outputs/E20_out.pdbqt, E20_raw
create E20_pose1, E20_raw, 1, 1
delete E20_raw

load results/docking_outputs/ligand_HUP.pdbqt, HUP_raw
create HUP_pose1, HUP_raw, 1, 1
delete HUP_raw

load results/docking_outputs/ligand_GNT.pdbqt, GNT_raw
create GNT_pose1, GNT_raw, 1, 1
delete GNT_raw

load results/docking_outputs/ligand_THA.pdbqt, THA_raw
create THA_pose1, THA_raw, 1, 1
delete THA_raw

load results/docking_outputs/ligand_RIV.pdbqt, RIV_raw
create RIV_pose1, RIV_raw, 1, 1
delete RIV_raw

# Define color-blind-safe Okabe-Ito colors matching generated plots
set_color oi_blue,    [0.000, 0.447, 0.698]  # Donepezil (E20)     #0072B2
set_color oi_orange,  [0.902, 0.624, 0.000]  # Huperzine A (HUP)   #E69F00
set_color oi_green,   [0.000, 0.620, 0.451]  # Galantamine (GNT)   #009E73
set_color oi_magenta, [0.800, 0.475, 0.655]  # Tacrine (THA)       #CC79A7
set_color oi_vermil,  [0.835, 0.369, 0.000]  # Rivastigmine (RIV)  #D55E00

# Display all Pose 1 structures as sticks (carbon colored by ligand)
select ligands_pose1, E20_pose1 or HUP_pose1 or GNT_pose1 or THA_pose1 or RIV_pose1
hide everything, ligands_pose1
show sticks, ligands_pose1
set stick_radius, 0.18, ligands_pose1

color oi_blue,    E20_pose1 and elem C
color oi_orange,  HUP_pose1 and elem C
color oi_green,   GNT_pose1 and elem C
color oi_magenta, THA_pose1 and elem C
color oi_vermil,  RIV_pose1 and elem C

util.cnc ligands_pose1

# Draw exact AutoDock Vina grid box wireframe (CGO)
python
from pymol import cmd
from pymol.cgo import BEGIN, LINES, END, COLOR, VERTEX, LINEWIDTH

cx, cy, cz = -14.23, -43.79, 27.57
sx, sy, sz = 20.0, 20.0, 20.0
x0, x1 = cx - sx / 2.0, cx + sx / 2.0
y0, y1 = cy - sy / 2.0, cy + sy / 2.0
z0, z1 = cz - sz / 2.0, cz + sz / 2.0

corners = [
    (x0, y0, z0), (x1, y0, z0), (x1, y1, z0), (x0, y1, z0),
    (x0, y0, z1), (x1, y0, z1), (x1, y1, z1), (x0, y1, z1),
]
edges = [
    (0, 1), (1, 2), (2, 3), (3, 0),
    (4, 5), (5, 6), (6, 7), (7, 4),
    (0, 4), (1, 5), (2, 6), (3, 7),
]

obj = [LINEWIDTH, 2.0, COLOR, 0.1, 0.1, 0.1, BEGIN, LINES]
for a, b in edges:
    obj.extend([VERTEX, *corners[a], VERTEX, *corners[b]])
obj.append(END)
cmd.load_cgo(obj, "vina_grid_box")

# Mark grid center
cmd.pseudoatom("grid_center", pos=[cx, cy, cz])
cmd.show("spheres", "grid_center")
cmd.set("sphere_scale", 0.35, "grid_center")
cmd.color("black", "grid_center")
python end

# Camera framing centered on the grid box (no interaction lines generated)
zoom vina_grid_box, 4
set ray_opaque_background, 1
set antialias, 2
