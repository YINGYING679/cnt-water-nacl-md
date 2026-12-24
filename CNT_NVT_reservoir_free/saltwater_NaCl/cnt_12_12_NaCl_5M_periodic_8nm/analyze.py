#!/usr/bin/env python3
"""Run the shared water analysis and quantify sparse-ion motion in a periodic CNT."""

import argparse
import csv
import json
from pathlib import Path
import sys

import MDAnalysis as mda
import numpy as np


ROOT = Path(__file__).resolve().parent
TEMPLATE = ROOT.parent / "pure_water/cnt_10_10_periodic_8nm"
sys.path.insert(0, str(TEMPLATE))
import analyze as water_analysis


def load_ion_positions(nvt_dir, setup, n_frames):
    n_ions = setup["NaCl_pairs"]
    shape = (n_frames, 2, n_ions)
    z = np.zeros(shape, dtype=np.float32)
    inside = np.zeros(shape, dtype=bool)
    if not n_ions:
        return z, inside
    universe = mda.Universe(str(nvt_dir / "nvt.gro"), str(nvt_dir / "nvt.xtc"))
    groups = tuple(universe.select_atoms(f"resname {name} and name {name}") for name in ("Na", "Cl"))
    if any(len(group) != n_ions for group in groups) or len(universe.trajectory) != n_frames:
        raise ValueError("Ion topology or frame count differs from the prepared system.")
    carbon = universe.select_atoms("resname CNT and name C")
    center = carbon.positions[:, :2].mean(axis=0) / 10
    box = np.array(setup["box_nm"])
    radius = setup["radius_nm_for_normalization"]
    with universe.trajectory as trajectory:
        for i, frame in enumerate(trajectory):
            for kind, group in enumerate(groups):
                positions = group.positions / 10
                xy = positions[:, :2] - center
                xy -= box[:2] * np.rint(xy / box[:2])
                inside[i, kind] = np.linalg.norm(xy, axis=1) < radius
                z[i, kind] = positions[:, 2] % box[2]
    if not np.isfinite(z).all():
        raise ValueError("An ion has nonfinite coordinates.")
    return z, inside


def analyze_ions(args):
    setup = json.loads((args.nvt_dir.parent / "setup.json").read_text())
    output = args.nvt_dir / "analysis"
    summary_path = output / "summary.json"
    summary = json.loads(summary_path.read_text())
    n_frames = summary["checked_frames"]
    z, inside = load_ion_positions(args.nvt_dir, setup, n_frames)
    length = setup["box_nm"][2]
    radius = setup["radius_nm_for_normalization"]
    first_frame = round(args.from_ns * 1000 / water_analysis.FRAME_PS)
    interval = slice(first_frame, None)
    central = (inside & (np.abs(z - length / 2) < 2)).sum(axis=2)
    total = inside.sum(axis=2)
    np.savetxt(output / "ion_counts_20ps.csv",
               np.column_stack((np.arange(n_frames) * water_analysis.FRAME_PS, central, total))
                            [::water_analysis.ORIGIN_STRIDE],
               delimiter=",", fmt="%.1f,%d,%d,%d,%d", comments="",
               header="simulation_time_ps,central_Na,central_Cl,full_CNT_Na,full_CNT_Cl")
    central_molar_volume = water_analysis.AVOGADRO_CONVERSION * setup["geometric_volume_nm3"] / 2
    concentrations = central[interval].mean(axis=0) / central_molar_volume
    salt = float(concentrations.mean())
    salt_ratio = salt / setup["reference_Csalt_bulk_M"]
    summary.update({
        "nominal_reference_NaCl": setup["nominal_reference_NaCl"],
        "reference_Csalt_bulk_M": setup["reference_Csalt_bulk_M"],
        "NaCl_pairs_loaded": setup["NaCl_pairs"],
        "central_4nm_Csalt_M": salt,
        "central_4nm_Csalt_over_old_bulk": salt_ratio,
        "central_4nm_delta_theta_salt_nm": radius / 2 * (1 - salt_ratio),
        "central_4nm_delta_theta_water_nm": radius / 2 * (1 - summary["central_4nm_Cw_over_old_bulk"]),
        "central_4nm_net_charge_e": float((central[interval, 0] - central[interval, 1]).mean()),
        "ions": {},
    })
    with (output / "ion_diffusion_blocks.csv").open("w", newline="") as handle:
        writer = csv.writer(handle)
        writer.writerow(("species", "start_ns", "end_ns", "exploratory_Dz_1e-9_m2_s", "fit_R2",
                         "surviving_origin_ion_pairs_at_200ps"))
        for kind, name in enumerate(("Na", "Cl")):
            ref = setup["reference_ions"][name]
            concentration = float(concentrations[kind])
            ratio = concentration / ref["C_bulk_M"]
            ion_summary = {
                "number_loaded": setup["NaCl_pairs"],
                "frames_with_ion_outside_CNT": int(np.count_nonzero(~inside[:, kind].all(axis=1))),
                "central_4nm_mean_count": float(central[interval, kind].mean()),
                "central_4nm_C_M": concentration,
                "central_4nm_C_over_old_bulk": ratio,
                "central_4nm_delta_theta_nm": radius / 2 * (1 - ratio),
                "Dz_status": "no_ions_loaded",
                "exploratory_Dz_1e-9_m2_s": None,
                "exploratory_Dz_block_SEM_1e-9_m2_s": None,
                "exploratory_Dz_over_old_bulk_Dxy": None,
            }
            if setup["NaCl_pairs"]:
                blocks = water_analysis.diffusion_blocks(z[:, kind], inside[:, kind], length,
                                                         args.block_ns * 1000, include_pair_counts=True)
                writer.writerows((name, *block[:2], *(float(value) if np.isfinite(value) else ""
                                                       for value in block[2:4]), int(block[4]))
                                 for block in blocks)
                selected = blocks[blocks[:, 0] >= args.from_ns]
                estimates = selected[np.isfinite(selected[:, 2]) & (selected[:, 2] > 0), 2]
                ion_summary["positive_finite_fit_blocks"] = len(estimates)
                ion_summary["surviving_origin_ion_pairs_at_200ps"] = int(selected[:, 4].sum())
                ion_summary["Dz_status"] = "few_ions_exploratory" if len(estimates) else "no_positive_finite_fits"
                if len(estimates):
                    mean = float(estimates.mean())
                    ion_summary["exploratory_Dz_1e-9_m2_s"] = mean
                    ion_summary["exploratory_Dz_over_old_bulk_Dxy"] = mean / ref["Dxy_bulk_1e-9_m2_s"]
                if len(estimates) > 1:
                    ion_summary["exploratory_Dz_block_SEM_1e-9_m2_s"] = float(
                        estimates.std(ddof=1) / np.sqrt(len(estimates))
                    )
            summary["ions"][name] = ion_summary
    summary_path.write_text(json.dumps(summary, indent=2, allow_nan=False) + "\n")
    print(json.dumps({"nominal_reference_NaCl": setup["nominal_reference_NaCl"], "ions": summary["ions"]},
                     indent=2, allow_nan=False))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--nvt-dir", type=Path, required=True)
    parser.add_argument("--expected-rcoulomb", type=float)
    parser.add_argument("--from-ns", type=int, default=5)
    parser.add_argument("--end-ns", type=int, default=10)
    parser.add_argument("--block-ns", type=int, default=1)
    args = parser.parse_args()
    water_analysis.main()
    analyze_ions(args)
