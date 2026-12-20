#!/usr/bin/env python3
"""Generate publication-quality molecular docking figures (300 dpi PNG + SVG).

Read-only on all input files. Writes ONLY inside figures/png/ and figures/svg/.
Uses only matplotlib, pandas, and numpy (seaborn and RDKit are not installed).
"""

from __future__ import annotations

from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patches as patches
from matplotlib.lines import Line2D
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
DATA_CSV = ROOT / "results" / "tables" / "results_table.csv"
CONF_TXT = ROOT / "data" / "config" / "conf.txt"
RECEPTOR_PDBQT = ROOT / "data" / "receptor" / "receptor.pdbqt"
DOCK_OUT_DIR = ROOT / "results" / "docking_outputs"
PNG_DIR = ROOT / "figures" / "png"
SVG_DIR = ROOT / "figures" / "svg"

# Consistent canonical order (sorted most negative to least negative Pose 1 affinity)
LIGAND_ORDER = [
    "Donepezil (E20)",
    "Huperzine A (HUP)",
    "Galantamine (GNT)",
    "Tacrine (THA)",
    "Rivastigmine (RIV)",
]

LIGAND_FILES = {
    "Donepezil (E20)": "E20_out.pdbqt",
    "Huperzine A (HUP)": "ligand_HUP.pdbqt",
    "Galantamine (GNT)": "ligand_GNT.pdbqt",
    "Tacrine (THA)": "ligand_THA.pdbqt",
    "Rivastigmine (RIV)": "ligand_RIV.pdbqt",
}

# Color-blind-safe Okabe-Ito palette
OKABE_ITO = {
    "Donepezil (E20)": "#0072B2",
    "Huperzine A (HUP)": "#E69F00",
    "Galantamine (GNT)": "#009E73",
    "Tacrine (THA)": "#CC79A7",
    "Rivastigmine (RIV)": "#D55E00",
}

MARKERS = {
    "Donepezil (E20)": "o",
    "Huperzine A (HUP)": "s",
    "Galantamine (GNT)": "^",
    "Tacrine (THA)": "D",
    "Rivastigmine (RIV)": "v",
}


def setup_style() -> None:
    plt.rcParams.update(
        {
            "font.family": "DejaVu Sans",
            "font.size": 10,
            "axes.titlesize": 12,
            "axes.titleweight": "bold",
            "axes.labelsize": 10.5,
            "axes.edgecolor": "#333333",
            "axes.linewidth": 0.9,
            "xtick.color": "#222222",
            "ytick.color": "#222222",
            "legend.frameon": True,
            "legend.edgecolor": "#cccccc",
            "legend.facecolor": "white",
            "figure.facecolor": "white",
            "axes.facecolor": "white",
            "savefig.facecolor": "white",
            "svg.fonttype": "none",
        }
    )


def save_both(fig: plt.Figure, stem: str) -> None:
    PNG_DIR.mkdir(parents=True, exist_ok=True)
    SVG_DIR.mkdir(parents=True, exist_ok=True)
    fig.savefig(PNG_DIR / f"{stem}.png", dpi=300, bbox_inches="tight")
    fig.savefig(SVG_DIR / f"{stem}.svg", bbox_inches="tight")
    plt.close(fig)
    print(f"Saved {stem}.png (300 dpi) and {stem}.svg")


def parse_conf(path: Path) -> dict[str, float]:
    params: dict[str, float] = {}
    for line in path.read_text(encoding="utf-8").splitlines():
        line = line.strip()
        if "=" not in line:
            continue
        k, v = [p.strip() for p in line.split("=", 1)]
        try:
            params[k] = float(v)
        except ValueError:
            pass
    return params


def load_ca_coords(pdbqt_path: Path) -> np.ndarray:
    coords = []
    with pdbqt_path.open("r", encoding="utf-8", errors="replace") as fh:
        for line in fh:
            if line.startswith("ATOM  ") and line[12:16].strip() == "CA":
                x = float(line[30:38])
                y = float(line[38:46])
                z = float(line[46:54])
                coords.append((x, y, z))
    return np.array(coords)


def load_pose1_centroid(pdbqt_path: Path) -> np.ndarray:
    coords = []
    with pdbqt_path.open("r", encoding="utf-8", errors="replace") as fh:
        for line in fh:
            if line.startswith("ENDMDL"):
                break
            if line.startswith(("ATOM  ", "HETATM")):
                x = float(line[30:38])
                y = float(line[38:46])
                z = float(line[46:54])
                coords.append((x, y, z))
    return np.array(coords).mean(axis=0)


def fig1_best_affinity_bar(df: pd.DataFrame) -> None:
    best = (
        df[df["pose_rank"] == 1]
        .set_index("ligand_name")
        .reindex(LIGAND_ORDER)
        .reset_index()
    )
    # Reverse for horizontal bar so most negative appears at the top
    best_plot = best.iloc[::-1].reset_index(drop=True)
    y_pos = np.arange(len(best_plot))
    colors = [OKABE_ITO[name] for name in best_plot["ligand_name"]]

    fig, ax = plt.subplots(figsize=(8.6, 4.6))
    bars = ax.barh(
        y_pos,
        best_plot["affinity_kcal_mol"],
        color=colors,
        edgecolor="#222222",
        linewidth=0.7,
        height=0.62,
        zorder=3,
    )
    ax.axvline(0.0, color="#222222", linewidth=1.0, zorder=4)
    ax.grid(axis="x", linestyle="--", alpha=0.45, color="#888888", zorder=0)
    ax.set_yticks(y_pos)
    ax.set_yticklabels(best_plot["ligand_name"])
    ax.set_xlim(-14.6, 0.0)
    ax.set_xlabel("Predicted Binding Affinity (kcal/mol) — more negative indicates lower Vina score")
    ax.set_title("Best-Ranked (Pose 1) Predicted Binding Affinity per Ligand\nHuman AChE (PDB: 4EY7, Chain A) — AutoDock Vina")

    for bar, val in zip(bars, best_plot["affinity_kcal_mol"]):
        ax.text(
            val - 0.18,
            bar.get_y() + bar.get_height() / 2,
            f"{val:.3f}",
            va="center",
            ha="right",
            fontsize=9.5,
            fontweight="bold",
            color="#111111",
        )

    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    fig.text(
        0.01,
        -0.02,
        "Note: Computational scoring-function predictions only, not experimental binding affinities. Axis anchored at 0.0 kcal/mol.",
        fontsize=8,
        color="#555555",
        style="italic",
    )
    fig.tight_layout()
    save_both(fig, "fig1_best_affinity_bar")


def fig2_affinity_vs_pose_rank(df: pd.DataFrame) -> None:
    fig, ax = plt.subplots(figsize=(8.8, 5.2))
    for name in LIGAND_ORDER:
        sub = df[df["ligand_name"] == name].sort_values("pose_rank")
        ax.plot(
            sub["pose_rank"],
            sub["affinity_kcal_mol"],
            marker=MARKERS[name],
            color=OKABE_ITO[name],
            linewidth=2.0,
            markersize=6.5,
            markeredgecolor="#222222",
            markeredgewidth=0.5,
            label=name,
            zorder=3,
        )

    ax.axhline(0.0, color="#222222", linewidth=0.9, zorder=2)
    ax.set_xticks(range(1, 10))
    ax.set_xlim(0.7, 9.3)
    ax.set_ylim(-13.5, 0.0)
    ax.grid(True, linestyle="--", alpha=0.45, color="#888888", zorder=0)
    ax.set_xlabel("Docking Pose Rank (mode number)")
    ax.set_ylabel("Predicted Binding Affinity (kcal/mol)")
    ax.set_title("Predicted Binding Affinity Across Pose Ranks 1–9\nHuman AChE (PDB: 4EY7, Chain A) — AutoDock Vina")
    ax.legend(
        title="Ligand",
        loc="upper right",
        bbox_to_anchor=(1.0, 0.98),
        fontsize=9,
        title_fontsize=9.5,
    )
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    fig.text(
        0.01,
        -0.02,
        "Note: Computational scoring-function predictions only, not experimental binding affinities. Y-axis anchored at 0.0 kcal/mol.",
        fontsize=8,
        color="#555555",
        style="italic",
    )
    fig.tight_layout()
    save_both(fig, "fig2_affinity_vs_pose_rank")


def fig3_affinity_heatmap(df: pd.DataFrame) -> None:
    pivot = (
        df.pivot(index="ligand_name", columns="pose_rank", values="affinity_kcal_mol")
        .reindex(index=LIGAND_ORDER, columns=list(range(1, 10)))
    )
    data = pivot.to_numpy(dtype=float)

    # Full scale anchored at 0.0 kcal/mol to avoid exaggerating small differences
    vmin, vmax = -13.0, 0.0
    cmap = plt.get_cmap("viridis")

    fig, ax = plt.subplots(figsize=(10.2, 4.5))
    im = ax.imshow(data, cmap=cmap, vmin=vmin, vmax=vmax, aspect="auto")

    ax.set_xticks(np.arange(9))
    ax.set_xticklabels([str(i) for i in range(1, 10)])
    ax.set_yticks(np.arange(len(LIGAND_ORDER)))
    ax.set_yticklabels(LIGAND_ORDER)
    ax.set_xlabel("Docking Pose Rank (mode number)")
    ax.set_ylabel("Ligand")
    ax.set_title("Predicted Binding Affinity Heatmap (kcal/mol): Ligands vs. Pose Ranks 1–9\nHuman AChE (PDB: 4EY7, Chain A) — AutoDock Vina")

    # Cell borders
    ax.set_xticks(np.arange(-0.5, 9, 1), minor=True)
    ax.set_yticks(np.arange(-0.5, len(LIGAND_ORDER), 1), minor=True)
    ax.grid(which="minor", color="white", linestyle="-", linewidth=1.2)
    ax.tick_params(which="minor", bottom=False, left=False)

    # Text annotations with contrast check
    norm = plt.Normalize(vmin=vmin, vmax=vmax)
    for i in range(data.shape[0]):
        for j in range(data.shape[1]):
            val = data[i, j]
            r, g, b, _ = cmap(norm(val))
            lum = 0.2126 * r + 0.7152 * g + 0.0722 * b
            txt_color = "#111111" if lum > 0.52 else "#ffffff"
            ax.text(j, i, f"{val:.3f}", ha="center", va="center", color=txt_color, fontsize=8.4)

    cbar = fig.colorbar(im, ax=ax, pad=0.025, fraction=0.032)
    cbar.set_label("Predicted Binding Affinity (kcal/mol)", fontsize=10)

    fig.text(
        0.01,
        -0.02,
        "Note: Color scale spans -13.0 to 0.0 kcal/mol (anchored at zero). Rendered with matplotlib (seaborn not installed). Computational predictions only.",
        fontsize=8,
        color="#555555",
        style="italic",
    )
    fig.tight_layout()
    save_both(fig, "fig3_affinity_heatmap")


def fig4_rmsd_bounds(df: pd.DataFrame) -> None:
    fig, axes = plt.subplots(2, 3, figsize=(11.2, 6.6), sharex=True, sharey=True)
    axes_flat = axes.ravel()

    for idx, name in enumerate(LIGAND_ORDER):
        ax = axes_flat[idx]
        sub = df[df["ligand_name"] == name].sort_values("pose_rank")
        ranks = sub["pose_rank"].to_numpy()
        lb = sub["rmsd_lb_angstrom"].to_numpy()
        ub = sub["rmsd_ub_angstrom"].to_numpy()
        col = OKABE_ITO[name]

        ax.fill_between(ranks, lb, ub, color=col, alpha=0.18, zorder=1)
        ax.plot(ranks, lb, color=col, linestyle="-", marker="o", markersize=5.0, linewidth=1.8, label="RMSD l.b.", zorder=3)
        ax.plot(ranks, ub, color=col, linestyle="--", marker="s", markersize=4.6, linewidth=1.8, label="RMSD u.b.", zorder=3)
        ax.set_title(name, fontsize=10.5, fontweight="bold", color="#222222")
        ax.grid(True, linestyle="--", alpha=0.4, color="#888888", zorder=0)
        ax.set_xticks(range(1, 10))
        ax.set_xlim(0.7, 9.3)
        ax.set_ylim(0.0, 13.0)
        ax.spines["top"].set_visible(False)
        ax.spines["right"].set_visible(False)
        if idx in (0, 3):
            ax.set_ylabel("RMSD from Pose 1 (Å)")
        if idx in (3, 4):
            ax.set_xlabel("Docking Pose Rank")

    # Panel 6: dedicated legend / explanation box
    leg_ax = axes_flat[5]
    leg_ax.axis("off")
    legend_handles = [
        Line2D([0], [0], color="#333333", linestyle="-", marker="o", markersize=6, linewidth=1.8, label="RMSD lower bound (l.b.)"),
        Line2D([0], [0], color="#333333", linestyle="--", marker="s", markersize=5.5, linewidth=1.8, label="RMSD upper bound (u.b.)"),
        patches.Patch(facecolor="#888888", alpha=0.22, edgecolor="none", label="Span between l.b. and u.b."),
    ]
    leg_ax.legend(
        handles=legend_handles,
        title="RMSD Metrics (relative to Pose 1)",
        loc="center",
        fontsize=9.2,
        title_fontsize=9.8,
        frameon=True,
    )
    leg_ax.text(
        0.5,
        0.18,
        "All Pose 1 values equal 0.000 Å by definition.\nShared Y-axis anchored at 0.0 Å (0–13 Å).\nSource: output PDBQT REMARK VINA RESULT.",
        ha="center",
        va="center",
        fontsize=8.3,
        color="#444444",
        transform=leg_ax.transAxes,
    )

    # Also ensure x-label appears under panel 2 above empty legend space if desired
    axes_flat[2].tick_params(labelbottom=True)
    axes_flat[2].set_xlabel("Docking Pose Rank")

    fig.suptitle(
        "RMSD Lower and Upper Bounds Relative to Best Pose (Pose 1) per Ligand\nHuman AChE (PDB: 4EY7, Chain A) — AutoDock Vina",
        fontsize=12.5,
        fontweight="bold",
        y=0.99,
    )
    fig.tight_layout(rect=[0, 0, 1, 0.94])
    save_both(fig, "fig4_rmsd_bounds")


def fig5_grid_box_schematic() -> None:
    conf = parse_conf(CONF_TXT)
    cx, cy, cz = conf["center_x"], conf["center_y"], conf["center_z"]
    sx, sy, sz = conf["size_x"], conf["size_y"], conf["size_z"]

    ca = load_ca_coords(RECEPTOR_PDBQT)
    centroids = {name: load_pose1_centroid(DOCK_OUT_DIR / fname) for name, fname in LIGAND_FILES.items()}

    fig, axes = plt.subplots(1, 3, figsize=(13.2, 4.9))
    projections = [
        (0, 1, "X (Å)", "Y (Å)", cx, cy, sx, sy, "XY Projection (Top View)"),
        (0, 2, "X (Å)", "Z (Å)", cx, cz, sx, sz, "XZ Projection (Front View)"),
        (1, 2, "Y (Å)", "Z (Å)", cy, cz, sy, sz, "YZ Projection (Side View)"),
    ]

    for ax, (i, j, xlabel, ylabel, c1, c2, s1, s2, title) in zip(axes, projections):
        # Receptor C-alpha cloud for spatial context only
        ax.scatter(
            ca[:, i],
            ca[:, j],
            s=8,
            color="#bbbbbb",
            alpha=0.55,
            edgecolors="none",
            label="Receptor Cα atoms",
            zorder=1,
        )
        # Grid box rectangle (bold dark dashed edge with translucent fill)
        rect = patches.Rectangle(
            (c1 - s1 / 2, c2 - s2 / 2),
            s1,
            s2,
            linewidth=2.0,
            edgecolor="#111111",
            facecolor=(0.90, 0.95, 1.0, 0.30),
            linestyle="--",
            zorder=2,
            label="Vina grid box (20×20×20 Å)",
        )
        ax.add_patch(rect)
        # Center cross
        ax.scatter(
            [c1],
            [c2],
            marker="x",
            s=75,
            linewidths=2.0,
            color="#111111",
            zorder=5,
            label="Grid center",
        )
        # Pose 1 centroids
        for name in LIGAND_ORDER:
            pt = centroids[name]
            ax.scatter(
                [pt[i]],
                [pt[j]],
                marker=MARKERS[name],
                s=52,
                color=OKABE_ITO[name],
                edgecolors="#111111",
                linewidths=0.6,
                zorder=6,
                label=name,
            )

        ax.set_xlabel(xlabel)
        ax.set_ylabel(ylabel)
        ax.set_title(title, fontsize=10.5, fontweight="bold")
        ax.set_aspect("equal", adjustable="box")
        ax.grid(True, linestyle=":", alpha=0.45, color="#888888", zorder=0)

        # Dimension annotations on box edges
        ax.annotate(
            f"{s1:g} Å",
            xy=(c1, c2 - s2 / 2 - 2.2),
            ha="center",
            va="top",
            fontsize=8.2,
            color="#111111",
            fontweight="bold",
        )
        ax.annotate(
            f"{s2:g} Å",
            xy=(c1 - s1 / 2 - 1.8, c2),
            ha="right",
            va="center",
            rotation=90,
            fontsize=8.2,
            color="#111111",
            fontweight="bold",
        )

    # Single shared legend below panels
    handles, labels = axes[0].get_legend_handles_labels()
    fig.legend(
        handles,
        labels,
        loc="lower center",
        ncol=4,
        fontsize=8.6,
        frameon=True,
        bbox_to_anchor=(0.5, -0.05),
    )

    subtitle = (
        f"Center: X = {cx:.2f} Å, Y = {cy:.2f} Å, Z = {cz:.2f} Å  |  "
        f"Size: {sx:g} × {sy:g} × {sz:g} Å  |  "
        f"Bounds: X [{cx - sx/2:.2f}, {cx + sx/2:.2f}], "
        f"Y [{cy - sy/2:.2f}, {cy + sy/2:.2f}], "
        f"Z [{cz - sz/2:.2f}, {cz + sz/2:.2f}] Å"
    )
    fig.suptitle(
        f"AutoDock Vina Grid Box Schematic & Pose 1 Centroids (receptor.pdbqt Cα Context)\n{subtitle}",
        fontsize=11.0,
        fontweight="bold",
        y=1.02,
    )
    fig.tight_layout(rect=[0, 0.08, 1, 0.96])
    save_both(fig, "fig5_grid_box_schematic")


def main() -> None:
    setup_style()
    df = pd.read_csv(DATA_CSV)
    fig1_best_affinity_bar(df)
    fig2_affinity_vs_pose_rank(df)
    fig3_affinity_heatmap(df)
    fig4_rmsd_bounds(df)
    fig5_grid_box_schematic()


if __name__ == "__main__":
    main()
