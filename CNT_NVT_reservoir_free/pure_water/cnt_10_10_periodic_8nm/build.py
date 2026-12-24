#!/usr/bin/env python3
"""Build the 8 nm fixed-loading CNT(10,10) from the reservoir reference."""

import csv
import json
from pathlib import Path
from shutil import copyfile

import MDAnalysis as mda
import numpy as np
from scipy.spatial import cKDTree


ROOT = Path(__file__).resolve().parent
REFERENCE_ROOT = ROOT.parents[2] / "CNT_NPT"
OLD = REFERENCE_ROOT / "cnt_10_10"
SOURCE = OLD / "NPT/continue_20ns_to_500ns/npt_20ns_to_500ns.part0002"
LZ_NM = 8.0
RING_COUNT = 66
SLAB_NM = 4.0
AVOGADRO_CONVERSION = 0.602214076


def load_reference_row(path, cnt_index=10):
    with path.open(newline="") as handle:
        return next(row for row in csv.DictReader(handle) if row["CNT"] == f"({cnt_index},{cnt_index})")


def build_wall(reference_dir=OLD, cnt_index=10):
    lines = (reference_dir / "out.gro").read_text().splitlines()
    box = np.array([*map(float, lines[-1].split()[:2]), LZ_NM])
    wall = np.array([list(map(float, (line[20:28], line[28:36], line[36:44])))
                     for line in lines[2:-1] if line[5:10].strip() == "CNT"])
    heights = np.unique(wall[:, 2])
    rings = [wall[wall[:, 2] == height, :2] for height in heights[:2]]
    atoms_per_ring = 2 * cnt_index
    if wall.shape != (50 * atoms_per_ring, 3) or any(
        ring.shape != (atoms_per_ring, 2) for ring in rings
    ):
        raise ValueError(f"Unexpected carbon ring geometry for CNT({cnt_index},{cnt_index}).")
    xyz = np.repeat((np.arange(RING_COUNT) + 0.5) * box[2] / RING_COUNT, atoms_per_ring)
    carbon = np.column_stack((np.tile(np.vstack(rings), (RING_COUNT // 2, 1)), xyz))
    return carbon, box


def sample_water_snapshots(center, radius, box, source=SOURCE):
    universe = mda.Universe(f"{source}.gro", f"{source}.xtc")
    ow = universe.select_atoms("resname SOL and name OW")
    atom_ids = ow.indices[:, None] + np.arange(3)
    if not np.all(universe.atoms.names[atom_ids] == ["OW", "HW1", "HW2"]):
        raise ValueError("Unexpected water atom order in the reference trajectory.")
    samples = []
    for frame in np.linspace(145000, 235000, 19, dtype=int):
        ts = universe.trajectory[frame]
        if not 300_000 <= ts.time <= 500_000:
            raise ValueError(f"Reference frame time {ts.time} ps lies outside 300–500 ns.")
        source_box = ts.dimensions[:3] / 10.0
        xyz = universe.atoms.positions[atom_ids] / 10.0
        oxygen = xyz[:, 0].copy()
        shift = oxygen - np.array([*center, source_box[2] / 2.0])
        shift -= source_box * np.rint(shift / source_box)
        inside = ((np.abs(shift[:, 2]) < SLAB_NM / 2.0)
                  & (np.linalg.norm(shift[:, :2], axis=1) < radius))
        offsets = xyz[inside] - oxygen[inside, None, :]
        offsets -= source_box * np.rint(offsets / source_box)
        new_oxygen = shift[inside] + np.array([*center, SLAB_NM / 2.0])
        if np.any((new_oxygen[:, :2] < 0) | (new_oxygen[:, :2] >= box[:2])):
            raise ValueError("Water oxygens fall outside the transverse box.")
        samples.append((float(ts.time), new_oxygen[:, None, :] + offsets))
    universe.trajectory.close()
    return samples


def pack_water(samples, count, box, *, seed=101008, min_clearance=0.22):
    left_count = count // 2
    right_count = count - left_count
    rng = np.random.default_rng(seed)
    best = None
    for left_time, left in samples:
        if len(left) < left_count:
            continue
        left = left[rng.choice(len(left), left_count, replace=False)]
        tree = cKDTree(left[:, 0] % box, boxsize=box)
        for right_time, right in samples:
            if left_time == right_time or len(right) < right_count:
                continue
            right = right[rng.choice(len(right), right_count, replace=False)].copy()
            right[:, :, 2] += SLAB_NM
            clearance = float(tree.query(right[:, 0] % box)[0].min())
            if best is None or clearance > best[0]:
                best = (clearance, left_time, right_time, np.concatenate((left, right)))
    if best is None or best[0] < min_clearance:
        raise ValueError("Could not find two reference snapshots with sufficient O–O clearance.")
    return best


def write_system(carbon, water, box, output_dir=ROOT, reference_dir=OLD, cnt_index=10):
    count_carbon = len(carbon)
    count_water = len(water)
    count_atoms = count_carbon + 3 * count_water
    records = []

    def add_atom(residue_number, residue_name, atom_name, xyz):
        x, y, z = xyz
        records.append(f"{residue_number:5d}{residue_name:<5}{atom_name:>5}"
                       f"{len(records) + 1:5d}{x:8.3f}{y:8.3f}{z:8.3f}\n")

    for xyz in carbon:
        add_atom(1, "CNT", "C", xyz)
    for residue in range(count_water):
        for name, xyz in zip(("OW", "HW1", "HW2"), water[residue]):
            add_atom(residue + 2, "SOL", name, xyz)
    (output_dir / "out.gro").write_text(f"CNT({cnt_index},{cnt_index}) periodic 8 nm with SPC/E water\n"
                                        + f"{count_atoms:5d}\n" + "".join(records)
                                        + "".join(f"{width:12.5f}" for width in box) + "\n")
    old_itp = (reference_dir / "honeycombstructure.itp").read_text().splitlines(keepends=True)
    header = old_itp[:6]
    atom_line = old_itp[6].split()
    if len(atom_line) != 8 or atom_line[1:5] != ["C", "1", "CNT", "C"]:
        raise ValueError("Unexpected reference carbon ITP layout.")
    (output_dir / "honeycombstructure.itp").write_text("".join(header) + "".join(
        f"{i:7d}    C     1     CNT      C  {i:5d}   {atom_line[6]}    {atom_line[7]}\n"
        for i in range(1, count_carbon + 1)))
    copyfile(reference_dir / "spce.itp", output_dir / "spce.itp")
    old_top = (reference_dir / "topol.top").read_text()
    prefix = old_top[old_top.index("[ defaults ]"):old_top.index("[ system ]")]
    (output_dir / "topol.top").write_text(f"; Force-field terms from reservoir CNT({cnt_index},{cnt_index}).\n"
                                         + prefix + f"[ system ]\nPeriodic pure-water CNT({cnt_index},{cnt_index})\n\n"
                                         + "[ molecules ]\nHCS         1\n"
                                         + f"SOL         {count_water}\n")
    with (output_dir / "index.ndx").open("w") as handle:
        for name, first, last in (("System", 1, count_atoms), ("HCS", 1, count_carbon),
                                  ("Water", count_carbon + 1, count_atoms)):
            handle.write(f"[ {name} ]\n")
            for start in range(first, last + 1, 15):
                handle.write(" ".join(map(str, range(start, min(start + 15, last + 1)))) + "\n")


def main():
    results = REFERENCE_ROOT / "pure_water_deficit_length_i6_i30"
    ref = load_reference_row(results / "pure_water_ratio_simple_state_summary_i6_i40.csv")
    diff = load_reference_row(REFERENCE_ROOT / "pure_water_diffusion_i6_i30"
                              / "pure_water_Dparallel_over_Dbulkxy_i6_i40.csv")
    radius = float(ref["radius_nm"])
    density = float(ref["Cw_CNT_M"])
    volume = np.pi * radius ** 2 * LZ_NM
    count = round(density * AVOGADRO_CONVERSION * volume)
    carbon, box = build_wall()
    center = carbon[:, :2].mean(axis=0)
    samples = sample_water_snapshots(center, radius, box)
    clearance, left_time, right_time, water = pack_water(samples, count, box)
    wall_clearance = float(cKDTree(carbon % box, boxsize=box).query(water[:, 0] % box)[0].min())
    if wall_clearance < 0.23 or not np.isfinite(water).all():
        raise ValueError("Bad oxygen positions relative to the CNT wall.")
    write_system(carbon, water, box)
    diffusion_bulk = float(diff["Dbulk_xy_reservoir_1e-9_m2_per_s"])
    summary = {
        "reference": "CNT_NPT/cnt_10_10, reservoir, central 4.0 nm, 300–500 ns",
        "reference_Cw_CNT_M": density,
        "reference_Cw_bulk_M": float(ref["Cw_bulk_M"]),
        "reference_C_ratio": float(ref["Cw_CNT_over_Cw_bulk"]),
        "reference_Dz_1e-9_m2_s": float(ref["Dz_1e-9_m2_per_s"]),
        "reference_bulk_Dxy_1e-9_m2_s": diffusion_bulk,
        "reference_D_ratio": float(ref["Dz_1e-9_m2_per_s"]) / diffusion_bulk,
        "reference_central_4nm_count_from_density": density * AVOGADRO_CONVERSION * volume / 2,
        "box_nm": box.tolist(),
        "carbon_atoms": len(carbon),
        "water_molecules": count,
        "radius_nm_for_normalization": radius,
        "geometric_volume_nm3": volume,
        "initial_Cw_CNT_M": count / (AVOGADRO_CONVERSION * volume),
        "axial_repeat_units": RING_COUNT // 2,
        "axial_unit_spacing_nm": 2.0 * box[2] / RING_COUNT,
        "reference_axial_unit_spacing_nm": np.sqrt(3) * 0.142,
        "initial_water_snapshot_times_ps": [left_time, right_time],
        "initial_min_inter_half_OO_nm": clearance,
        "initial_min_C_OW_nm": wall_clearance,
    }
    (ROOT / "setup.json").write_text(json.dumps(summary, indent=2) + "\n")
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
