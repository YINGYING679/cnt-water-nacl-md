#!/usr/bin/env python3
"""Check the production trajectory and compare with the original reservoir system."""

import argparse
import json
import re
from pathlib import Path

import MDAnalysis as mda
import numpy as np


ROOT = Path(__file__).resolve().parent
NVT = ROOT / "NVT"
FRAME_PS = 2.0
ORIGIN_STRIDE = 10
AVOGADRO_CONVERSION = 0.602214076


def load_trajectory(setup, nvt_dir, frame_count, analysis_start_ps):
    universe = mda.Universe(str(nvt_dir / "nvt.gro"), str(nvt_dir / "nvt.xtc"))
    if len(universe.trajectory) != frame_count:
        raise ValueError(f"Expected {frame_count} frames, found {len(universe.trajectory)}.")
    water = universe.select_atoms("resname SOL and name OW")
    carbon = universe.select_atoms("resname CNT and name C")
    if (len(carbon), len(water)) != (setup["carbon_atoms"], setup["water_molecules"]):
        raise ValueError("The final topology disagrees with the initial carbon or water count.")
    box = np.array(setup["box_nm"])
    center_xy = carbon.positions[:, :2].mean(axis=0) / 10.0
    radius = setup["radius_nm_for_normalization"]
    wrapped_z = np.empty((frame_count, len(water)), dtype=np.float32)
    radial_inside = np.empty(wrapped_z.shape, dtype=bool)
    central_count = np.empty(frame_count, dtype=int)
    radial_edges = np.r_[np.arange(0.0, radius, 0.02), radius]
    radial_counts = np.zeros(radial_edges.size - 1, dtype=np.int64)
    radial_samples = 0
    fixed_box = True
    time_grid = True
    for i, frame in enumerate(universe.trajectory):
        fixed_box &= bool(np.allclose(frame.dimensions[:3] / 10.0, box, atol=1e-4, rtol=0))
        time_grid &= abs(frame.time - i * FRAME_PS) < 0.1
        position = water.positions / 10.0
        xy = position[:, :2] - center_xy
        xy -= box[:2] * np.rint(xy / box[:2])
        radial_distance = np.linalg.norm(xy, axis=1)
        radial_inside[i] = radial_distance < radius
        wrapped_z[i] = position[:, 2] % box[2]
        central_count[i] = np.count_nonzero(radial_inside[i] & (np.abs(wrapped_z[i] - box[2] / 2) < 2))
        if frame.time >= analysis_start_ps and i % ORIGIN_STRIDE == 0:
            radial_counts += np.histogram(radial_distance, bins=radial_edges)[0]
            radial_samples += 1
    universe.trajectory.close()
    if not fixed_box or not time_grid or not np.isfinite(wrapped_z).all():
        raise ValueError("Box lengths, frame times or coordinates failed trajectory verification.")
    return wrapped_z, radial_inside, central_count, radial_edges, radial_counts, radial_samples


def diffusion_blocks(wrapped_z, radial_inside, lz, block_ps, *, include_pair_counts=False):
    steps = np.diff(wrapped_z, axis=0).astype(np.float64)
    steps -= lz * np.rint(steps / lz)
    unwrapped = np.vstack((wrapped_z[:1], wrapped_z[:1] + steps.cumsum(axis=0)))
    del steps
    out_count = (~radial_inside).cumsum(axis=0, dtype=np.int32)
    lags = np.arange(10, 101)
    n_per_block = round(block_ps / FRAME_PS)
    rows = []
    for start in range(0, len(wrapped_z) - 1, n_per_block):
        stop = start + n_per_block
        origins = np.arange(start, stop - lags[-1] + 1, ORIGIN_STRIDE)
        origin_z = unwrapped[origins]
        outside_at_origin = out_count[origins]
        inside_at_origin = radial_inside[origins]
        msd = []
        for lag in lags:
            ends = origins + lag
            accepted = inside_at_origin & (out_count[ends] == outside_at_origin)
            dz = unwrapped[ends] - origin_z
            msd.append(np.mean(np.square(dz[accepted])) if accepted.any() else np.nan)
        msd = np.asarray(msd)
        if np.isfinite(msd).all():
            lag_ps = lags * FRAME_PS
            slope, intercept = np.polyfit(lag_ps, msd, 1)
            residual = msd - (slope * lag_ps + intercept)
            total_variance = np.sum((msd - msd.mean()) ** 2)
            r_squared = 1 - np.dot(residual, residual) / total_variance if total_variance else np.nan
        elif include_pair_counts:
            slope = r_squared = np.nan
        else:
            raise ValueError(f"Insufficient MSD sampling for block starting at {start * FRAME_PS} ps.")
        row = (start * FRAME_PS / 1000, stop * FRAME_PS / 1000, 500 * slope, r_squared)
        rows.append((*row, np.count_nonzero(accepted)) if include_pair_counts else row)
    return np.asarray(rows)


def check_logs(nvt_dir):
    problems = re.compile(r"(?:LINCS WARNING|Water molecule starting at atom .*can not be settled|"
                          r"Fatal error|Segmentation fault|non-finite|\bnan\b)", re.IGNORECASE)
    em_log = nvt_dir.parent / "EM/em.log"
    for path in (em_log, nvt_dir / "nvt.log"):
        with path.open() as handle:
            for line in handle:
                if problems.search(line):
                    raise ValueError(f"{path.name}: {line.strip()}")
    text = em_log.read_text()
    match = re.search(r"Maximum force\s*=\s*([\d.eE+-]+)", text)
    if not match or float(match.group(1)) >= 1000.0:
        raise ValueError("Cannot confirm EM reached the original force tolerance.")
    return float(match.group(1))


def logged_coulomb_cutoff(nvt_dir):
    with (nvt_dir / "nvt.log").open() as handle:
        cutoff = None
        for line in handle:
            match = re.search(r"^\s*rcoulomb\s*=\s*([\d.]+)", line)
            tuned = re.search(r"optimal pme grid .*coulomb cutoff\s+([\d.]+)", line)
            if tuned or match:
                cutoff = float((tuned or match).group(1))
    if cutoff is None:
        raise ValueError("Could not find the Coulomb cutoff in the MD log.")
    return cutoff


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--nvt-dir", type=Path, default=NVT)
    parser.add_argument("--expected-rcoulomb", type=float)
    parser.add_argument("--end-ns", type=int, default=10)
    parser.add_argument("--from-ns", type=int, default=5)
    parser.add_argument("--block-ns", type=int, default=1)
    args = parser.parse_args()
    if (args.block_ns <= 0 or args.from_ns < 0 or args.from_ns >= args.end_ns
            or args.from_ns % args.block_ns or args.end_ns % args.block_ns
            or args.end_ns - args.from_ns < 2 * args.block_ns):
        parser.error("The analysis window must contain at least two complete diffusion blocks.")
    frame_count = round(args.end_ns * 1000 / FRAME_PS) + 1
    analysis_start_ps = args.from_ns * 1000
    setup = json.loads((args.nvt_dir.parent / "setup.json").read_text())
    force_max = check_logs(args.nvt_dir)
    cutoff = logged_coulomb_cutoff(args.nvt_dir)
    if args.expected_rcoulomb is not None and not np.isclose(cutoff, args.expected_rcoulomb, atol=1e-4):
        raise ValueError(f"Logged Coulomb cutoff was {cutoff} nm, expected {args.expected_rcoulomb} nm.")
    wrapped_z, inside, central, radial_edges, radial_counts, radial_samples = load_trajectory(
        setup, args.nvt_dir, frame_count, analysis_start_ps
    )
    blocks = diffusion_blocks(wrapped_z, inside, setup["box_nm"][2], args.block_ns * 1000)
    analysis_frames = slice(round(analysis_start_ps / FRAME_PS), None)
    total_inside = np.count_nonzero(inside, axis=1)
    bulk_conc = setup["reference_Cw_bulk_M"]
    bulk_diff = setup["reference_bulk_Dxy_1e-9_m2_s"]
    volume = setup["geometric_volume_nm3"]
    full_conc = float(total_inside[analysis_frames].mean()) / (AVOGADRO_CONVERSION * volume)
    central_conc = float(central[analysis_frames].mean()) / (AVOGADRO_CONVERSION * volume / 2.0)
    late_diffusion = blocks[blocks[:, 0] >= args.from_ns, 2]
    diffusion = float(late_diffusion.mean())
    if diffusion <= 0 or not np.isfinite(diffusion):
        raise ValueError("The late-window MSD fit did not give a finite positive D_z.")
    analysis = args.nvt_dir / "analysis"
    analysis.mkdir(exist_ok=True)
    np.savetxt(analysis / "water_counts_20ps.csv",
               np.column_stack((np.arange(frame_count) * FRAME_PS, central, total_inside))[::10],
               fmt="%.1f,%d,%d", delimiter=",", comments="",
               header="simulation_time_ps,central_4nm_water_molecules,full_8nm_water_molecules")
    np.savetxt(analysis / "diffusion_blocks.csv", np.column_stack((blocks, blocks[:, 2] / bulk_diff)),
               fmt="%.8g", delimiter=",", comments="",
               header="start_ns,end_ns,Dz_1e-9_m2_s,fit_R2,Dz_over_old_bulk_Dxy")
    shell_volumes = np.pi * np.diff(radial_edges ** 2) * setup["box_nm"][2]
    mean_shell_counts = radial_counts / radial_samples
    np.savetxt(analysis / f"radial_water_{args.from_ns}_{args.end_ns}ns.csv",
               np.column_stack(((radial_edges[:-1] + radial_edges[1:]) / 2,
                                mean_shell_counts, mean_shell_counts / (AVOGADRO_CONVERSION * shell_volumes))),
               fmt="%.8g", delimiter=",", comments="",
               header="r_nm,mean_water_molecules_per_shell,Cw_M")
    summary = {
        "checked_frames": frame_count,
        "frame_interval_ps": FRAME_PS,
        "box_nm": setup["box_nm"],
        "logged_rcoulomb_nm": cutoff,
        "EM_Fmax_kJ_mol_nm": force_max,
        "descriptive_analysis_window_ns": [args.from_ns, args.end_ns],
        "diffusion_block_ns": args.block_ns,
        "MSD_fit_window_ps": [20, 200],
        "MSD_time_origin_spacing_ps": FRAME_PS * ORIGIN_STRIDE,
        "frames_with_any_water_outside_CNT": int(np.count_nonzero(~inside.all(axis=1))),
        "central_4nm_water_count_mean": float(central[analysis_frames].mean()),
        "central_4nm_water_count_SD": float(central[analysis_frames].std(ddof=1)),
        "full_8nm_water_count_mean": float(total_inside[analysis_frames].mean()),
        "central_4nm_Cw_M": central_conc,
        "full_8nm_Cw_M": full_conc,
        "central_4nm_Cw_over_old_bulk": central_conc / bulk_conc,
        "full_8nm_Cw_over_old_bulk": full_conc / bulk_conc,
        "old_Cw_over_old_bulk": setup["reference_C_ratio"],
        "Dz_1e-9_m2_s": diffusion,
        "Dz_block_SEM_1e-9_m2_s": float(late_diffusion.std(ddof=1) / np.sqrt(len(late_diffusion))),
        "Dz_over_old_bulk_Dxy": diffusion / bulk_diff,
        "old_Dz_over_old_bulk_Dxy": setup["reference_D_ratio"],
    }
    (analysis / "summary.json").write_text(json.dumps(summary, indent=2) + "\n")
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
