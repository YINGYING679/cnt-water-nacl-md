#!/usr/bin/env python3
"""Estimate axial ionic conductivity from a completed 10 ns coordinate trajectory."""

import argparse
import csv
import json
from pathlib import Path

import MDAnalysis as mda
import numpy as np
from scipy.constants import Boltzmann, elementary_charge


FRAME_PS = 2.0
DURATION_PS = 10_000.0
BLOCK_PS = 2_000.0
WINDOWS_PS = ((20, 200), (100, 400), (200, 600))
TEMPERATURE_K = 300.0


def load_ion_coordinates(nvt_dir, setup):
    trajectory_path = nvt_dir / "nvt.xtc"
    structure_path = nvt_dir / "nvt.gro"
    for path in (trajectory_path, structure_path):
        if not path.is_file():
            raise FileNotFoundError(f"Waiting for completed NVT output: {path}")
    universe = mda.Universe(str(structure_path), str(trajectory_path))
    na = universe.select_atoms("resname Na and name Na")
    cl = universe.select_atoms("resname Cl and name Cl")
    if len(na) != len(cl) or len(na) != setup["NaCl_pairs"]:
        raise ValueError(f"The ion topology disagrees with the fixed loading recorded in {nvt_dir.parent}.")
    groups = na + cl
    charges = np.r_[np.ones(len(na)), -np.ones(len(cl))]
    box = np.array(setup["box_nm"])
    carbon = universe.select_atoms("resname CNT and name C")
    center = carbon.positions[:, :2].mean(axis=0, dtype=np.float64) / 10
    radius = setup["radius_nm_for_normalization"]
    n_frames = int(DURATION_PS / FRAME_PS) + 1
    if len(universe.trajectory) != n_frames:
        raise ValueError(f"Expected {n_frames} frames through 10 ns in {trajectory_path}.")
    positions = np.empty((n_frames, len(groups)), dtype=np.float64)
    frames_outside = 0
    with universe.trajectory as trajectory:
        for i, frame in enumerate(trajectory):
            if not np.isclose(frame.time, FRAME_PS * i, rtol=0, atol=0.1):
                raise ValueError(f"Unexpected time {frame.time} ps at frame {i}.")
            if not np.allclose(frame.dimensions[:3] / 10, box, rtol=0, atol=1e-4):
                raise ValueError(f"The box changed at frame {i}.")
            xyz = groups.positions / 10
            xy = xyz[:, :2] - center
            xy -= box[:2] * np.rint(xy / box[:2])
            frames_outside += int(np.any(np.linalg.norm(xy, axis=1) >= radius))
            positions[i] = xyz[:, 2]
    if not np.isfinite(positions).all():
        raise ValueError("An ion has nonfinite coordinates.")
    return positions, charges, float(box[2]), frames_outside


def collective_charge_displacement(positions, charges, length):
    increments = np.diff(positions, axis=0)
    increments -= length * np.rint(increments / length)
    return np.r_[0.0, np.cumsum(increments @ charges)]


def squared_displacement(charge_coordinate, lags):
    return np.array([np.mean((charge_coordinate[lag:] - charge_coordinate[:-lag]) ** 2) for lag in lags])


def conductivity_scale(volume_nm3):
    # Convert e² nm²/ps to C² m²/s and nm³ to m³ in the axial Einstein–Helfand relation.
    return elementary_charge ** 2 * 1e-6 / (2 * Boltzmann * TEMPERATURE_K * volume_nm3 * 1e-27)


def fit_windows(lag_ps, curve, block_curves, scale):
    results = []
    for lower, upper in WINDOWS_PS:
        mask = (lag_ps >= lower) & (lag_ps <= upper)
        x = lag_ps[mask]
        slope, intercept = np.polyfit(x, curve[mask], 1)
        block_values = scale * np.polyfit(x, block_curves[:, mask].T, 1)[0]
        residual = curve[mask] - (slope * x + intercept)
        total = np.sum((curve[mask] - curve[mask].mean()) ** 2)
        results.append({
            "lag_fit_ps": [lower, upper],
            "pooled_sigma_z_S_per_m": float(scale * slope),
            "pooled_Fit_R2": float(1 - np.dot(residual, residual) / total) if total > 0 else None,
            "block_mean_sigma_z_S_per_m": float(block_values.mean()),
            "block_SEM_sigma_z_S_per_m": float(block_values.std(ddof=1) / np.sqrt(len(block_values))),
            "block_sigma_z_S_per_m": block_values.tolist(),
        })
    return results


def analyze(nvt_dir):
    setup = json.loads((nvt_dir.parent / "setup.json").read_text())
    if setup["NaCl_pairs"] == 0:
        print(f'{setup["nominal_reference_NaCl"]}: no explicit charge carriers; no ion trajectory fit.')
        return
    positions, charges, length, frames_outside = load_ion_coordinates(nvt_dir, setup)
    charge_coordinate = collective_charge_displacement(positions, charges, length)
    lags = np.arange(1, int(max(upper for _, upper in WINDOWS_PS) / FRAME_PS) + 1)
    lag_ps = lags * FRAME_PS
    block_steps = int(BLOCK_PS / FRAME_PS)
    block_curves = np.array([squared_displacement(charge_coordinate[start:start + block_steps + 1], lags)
                             for start in range(0, len(charge_coordinate) - 1, block_steps)])
    curve = squared_displacement(charge_coordinate, lags)
    volume = setup["geometric_volume_nm3"]
    fits = fit_windows(lag_ps, curve, block_curves, conductivity_scale(volume))
    summary = {
        "method": "axial Einstein–Helfand from all loaded ions with unwrapped z coordinates",
        "nominal_reference_NaCl": setup["nominal_reference_NaCl"],
        "NaCl_pairs": setup["NaCl_pairs"],
        "tube_geometric_volume_nm3": volume,
        "temperature_K": TEMPERATURE_K,
        "trajectory_ns": [0, DURATION_PS / 1000],
        "frame_interval_ps": FRAME_PS,
        "frames_with_ion_outside_CNT": frames_outside,
        "block_length_ns": BLOCK_PS / 1000,
        "fit_window_diagnostics": fits,
    }
    output = nvt_dir / "analysis"
    output.mkdir(exist_ok=True)
    with (output / "ionic_conductivity_charge_msd.csv").open("w", newline="") as handle:
        writer = csv.writer(handle)
        writer.writerow(["lag_ps", "pooled_charge_msd_e2_nm2", *(
            f"block_{i}_charge_msd_e2_nm2" for i in range(1, len(block_curves) + 1))])
        writer.writerows(np.column_stack((lag_ps, curve, block_curves.T)))
    (output / "ionic_conductivity_einstein_helfand.json").write_text(json.dumps(summary, indent=2) + "\n")
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--nvt-dir", type=Path, required=True)
    analyze(parser.parse_args().nvt_dir)
