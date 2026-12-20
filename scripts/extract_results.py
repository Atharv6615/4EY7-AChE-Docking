#!/usr/bin/env python3
"""Parse AutoDock Vina docking output PDBQT files and cross-check logs and run_log.csv.

Read-only on all input files. Writes ONLY inside results/tables/:
  - results/tables/results_table.csv
  - results/tables/best_poses_summary.csv
"""

from __future__ import annotations

import csv
import os
import re
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
DOCK_OUT_DIR = ROOT / "results" / "docking_outputs"
LOG_DIR = ROOT / "results" / "logs"
OUT_DIR = ROOT / "results" / "tables"

LIGANDS = [
    ("E20", "Donepezil (E20)", "E20_out.pdbqt", None, "E20_donepezil"),
    ("HUP", "Huperzine A (HUP)", "ligand_HUP.pdbqt", "HUP_log.txt", "huperzineA"),
    ("GNT", "Galantamine (GNT)", "ligand_GNT.pdbqt", "GNT_log.txt", "galantamine"),
    ("THA", "Tacrine (THA)", "ligand_THA.pdbqt", "THA_log.txt", "tacrine"),
    ("RIV", "Rivastigmine (RIV)", "ligand_RIV.pdbqt", "RIV_log.txt", "rivastigmine"),
]


def read_text_bom_aware(path: Path) -> str:
    raw = path.read_bytes()
    if raw.startswith(b"\xff\xfe"):
        return raw.decode("utf-16-le").lstrip("\ufeff")
    if raw.startswith(b"\xfe\xff"):
        return raw.decode("utf-16-be").lstrip("\ufeff")
    if raw.startswith(b"\xef\xbb\xbf"):
        return raw.decode("utf-8-sig")
    return raw.decode("utf-8", errors="replace")


def parse_pdbqt_results(path: Path) -> list[dict]:
    rows = []
    current_model = None
    for line in read_text_bom_aware(path).splitlines():
        if line.startswith("MODEL "):
            current_model = int(line.split()[1])
        elif line.startswith("REMARK VINA RESULT:"):
            vals = line.split(":", 1)[1].split()
            rows.append(
                {
                    "pose_rank": current_model if current_model is not None else len(rows) + 1,
                    "affinity_kcal_mol": float(vals[0]),
                    "rmsd_lb_angstrom": float(vals[1]),
                    "rmsd_ub_angstrom": float(vals[2]),
                }
            )
    return rows


def parse_log_results(path: Path) -> list[dict]:
    rows = []
    pattern = re.compile(r"^\s*(\d+)\s+(-?\d+(?:\.\d+)?)\s+(\d+(?:\.\d+)?)\s+(\d+(?:\.\d+)?)\s*$")
    for line in read_text_bom_aware(path).splitlines():
        m = pattern.match(line)
        if m:
            rows.append(
                {
                    "pose_rank": int(m.group(1)),
                    "affinity_kcal_mol": float(m.group(2)),
                    "rmsd_lb_angstrom": float(m.group(3)),
                    "rmsd_ub_angstrom": float(m.group(4)),
                }
            )
    return rows


def parse_active_torsions(path: Path) -> int | None:
    pattern = re.compile(r"REMARK\s+(\d+)\s+active torsions:")
    for line in read_text_bom_aware(path).splitlines():
        m = pattern.search(line)
        if m:
            return int(m.group(1))
    return None


def parse_run_log_csv(path: Path) -> dict[str, float]:
    out = {}
    with path.open("r", encoding="utf-8", newline="") as fh:
        reader = csv.DictReader(fh)
        for row in reader:
            name = row["ligand"].strip()
            val = float(row["best_affinity_kcal_mol"].strip())
            out[name] = val
    return out


def main() -> None:
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    run_log_map = parse_run_log_csv(OUT_DIR / "run_log.csv")

    all_rows = []
    summary_rows = []
    rounding_notes = []

    for lig_id, lig_name, pdbqt_file, log_file, csv_key in LIGANDS:
        pdbqt_path = DOCK_OUT_DIR / pdbqt_file
        pdb_rows = parse_pdbqt_results(pdbqt_path)
        assert len(pdb_rows) == 9, f"{pdbqt_file}: expected 9 poses, got {len(pdb_rows)}"

        torsions = parse_active_torsions(pdbqt_path)

        # Cross-check against run_log.csv (Pose 1)
        assert csv_key in run_log_map, f"Missing {csv_key} in run_log.csv"
        csv_val = run_log_map[csv_key]
        assert abs(pdb_rows[0]["affinity_kcal_mol"] - csv_val) < 1e-6, (
            f"Mismatch for {lig_id}: pdbqt={pdb_rows[0]['affinity_kcal_mol']} vs run_log.csv={csv_val}"
        )

        # Cross-check against log file if present
        log_present = False
        if log_file is not None and (LOG_DIR / log_file).exists():
            log_present = True
            log_rows = parse_log_results(LOG_DIR / log_file)
            assert len(log_rows) == len(pdb_rows), f"{log_file} row count mismatch"
            for pr, lr in zip(pdb_rows, log_rows):
                assert pr["pose_rank"] == lr["pose_rank"]
                assert abs(pr["affinity_kcal_mol"] - lr["affinity_kcal_mol"]) < 1e-6, (
                    f"Affinity mismatch {lig_id} pose {pr['pose_rank']}: {pr} vs {lr}"
                )
                assert abs(pr["rmsd_lb_angstrom"] - lr["rmsd_lb_angstrom"]) <= 0.0051, (
                    f"RMSD l.b. mismatch {lig_id} pose {pr['pose_rank']}: {pr} vs {lr}"
                )
                assert abs(pr["rmsd_ub_angstrom"] - lr["rmsd_ub_angstrom"]) <= 0.0051, (
                    f"RMSD u.b. mismatch {lig_id} pose {pr['pose_rank']}: {pr} vs {lr}"
                )
                if (
                    pr["rmsd_lb_angstrom"] != lr["rmsd_lb_angstrom"]
                    or pr["rmsd_ub_angstrom"] != lr["rmsd_ub_angstrom"]
                ):
                    rounding_notes.append(
                        f"{lig_id} pose {pr['pose_rank']}: "
                        f"PDBQT=({pr['rmsd_lb_angstrom']:.3f}, {pr['rmsd_ub_angstrom']:.3f}) vs "
                        f"LOG=({lr['rmsd_lb_angstrom']}, {lr['rmsd_ub_angstrom']})"
                    )

        for r in pdb_rows:
            all_rows.append(
                {
                    "ligand_id": lig_id,
                    "ligand_name": lig_name,
                    "source_file": pdbqt_file,
                    "pose_rank": r["pose_rank"],
                    "affinity_kcal_mol": f"{r['affinity_kcal_mol']:.3f}",
                    "rmsd_lb_angstrom": f"{r['rmsd_lb_angstrom']:.3f}",
                    "rmsd_ub_angstrom": f"{r['rmsd_ub_angstrom']:.3f}",
                }
            )

        affs = [r["affinity_kcal_mol"] for r in pdb_rows]
        best_aff = min(affs)
        worst_aff = max(affs)
        summary_rows.append(
            {
                "ligand_id": lig_id,
                "ligand_name": lig_name,
                "best_affinity_kcal_mol": best_aff,
                "worst_affinity_kcal_mol": worst_aff,
                "affinity_range_kcal_mol": worst_aff - best_aff,
                "active_torsions": torsions if torsions is not None else "not found",
                "num_poses": len(pdb_rows),
                "source_file": pdbqt_file,
                "log_file_present": log_file if log_present else "not found in the folder",
            }
        )

    # Sort summary by best affinity (most negative first)
    summary_rows.sort(key=lambda d: d["best_affinity_kcal_mol"])
    rank_order = {d["ligand_id"]: i + 1 for i, d in enumerate(summary_rows)}

    # Sort all_rows by ligand rank then pose rank
    all_rows.sort(key=lambda d: (rank_order[d["ligand_id"]], d["pose_rank"]))

    results_csv = OUT_DIR / "results_table.csv"
    with results_csv.open("w", encoding="utf-8", newline="") as fh:
        fieldnames = [
            "ligand_id",
            "ligand_name",
            "source_file",
            "pose_rank",
            "affinity_kcal_mol",
            "rmsd_lb_angstrom",
            "rmsd_ub_angstrom",
        ]
        writer = csv.DictWriter(fh, fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(all_rows)

    summary_csv = OUT_DIR / "best_poses_summary.csv"
    with summary_csv.open("w", encoding="utf-8", newline="") as fh:
        fieldnames = [
            "rank",
            "ligand_id",
            "ligand_name",
            "best_affinity_kcal_mol",
            "worst_affinity_kcal_mol",
            "affinity_range_kcal_mol",
            "active_torsions",
            "num_poses",
            "source_file",
            "log_file_present",
        ]
        writer = csv.DictWriter(fh, fieldnames=fieldnames)
        writer.writeheader()
        for i, d in enumerate(summary_rows, 1):
            writer.writerow(
                {
                    "rank": i,
                    "ligand_id": d["ligand_id"],
                    "ligand_name": d["ligand_name"],
                    "best_affinity_kcal_mol": f"{d['best_affinity_kcal_mol']:.3f}",
                    "worst_affinity_kcal_mol": f"{d['worst_affinity_kcal_mol']:.3f}",
                    "affinity_range_kcal_mol": f"{d['affinity_range_kcal_mol']:.3f}",
                    "active_torsions": d["active_torsions"],
                    "num_poses": d["num_poses"],
                    "source_file": d["source_file"],
                    "log_file_present": d["log_file_present"],
                }
            )

    print(f"Wrote {results_csv} ({len(all_rows)} rows)")
    print(f"Wrote {summary_csv} ({len(summary_rows)} rows)")
    print(f"Rounding diffs (PDBQT vs LOG, <=0.005 A): {len(rounding_notes)}")
    for n in rounding_notes:
        print(f"  - {n}")


if __name__ == "__main__":
    main()
