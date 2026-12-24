#!/usr/bin/env python3
"""Build the fixed-loading, reservoir-free CNT(10,10) NaCl reference series."""

import argparse
import csv
import json
from pathlib import Path
from shutil import copyfile
import sys
from tempfile import TemporaryDirectory

import MDAnalysis as mda
import numpy as np
from scipy.spatial import cKDTree


ROOT = Path(__file__).resolve().parent
TEMPLATE = ROOT.parent / "pure_water/cnt_10_10_periodic_8nm"
NPT_ROOT = ROOT.parents[1] / "CNT_NPT_NaCl_rigid_only"
CONCENTRATIONS = ("0.2M", "1M", "2M", "3M", "4M", "5M")
ION_NAMES = ("Na", "Cl")
sys.path.insert(0, str(TEMPLATE))
from build import AVOGADRO_CONVERSION, SLAB_NM, build_wall


def reference_row(path, concentration):
    with path.open(newline="") as handle:
        return next(row for row in csv.DictReader(handle)
                    if row["CNT"] == "(10,10)" and row["nominal_concentration"] == concentration)


def snapshot_samples(reference, center, radius, required_pairs):
    prefix = reference / "NPT/continue_20ns_to_500ns/npt_20ns_to_500ns.part0002"
    universe = mda.Universe(f"{prefix}.gro", f"{prefix}.xtc")
    water_index = universe.select_atoms("resname SOL and name OW").indices[:, None] + np.arange(3)
    if not np.all(universe.atoms.names[water_index] == ["OW", "HW1", "HW2"]):
        raise ValueError(f"Unexpected SPC/E ordering in {prefix}.")
    ions = [universe.select_atoms(f"resname {name} and name {name}") for name in ION_NAMES]
    samples = []
    with universe.trajectory as trajectory:
        # 91 frames cover 310–490 ns at 2 ns intervals for the sparse-ion cases.
        for frame in np.linspace(145_000, 235_000, 91 if required_pairs else 19, dtype=int):
            ts = trajectory[frame]
            if not 300_000 <= ts.time <= 500_000:
                raise ValueError(f"Unexpected reference trajectory time {ts.time} ps.")
            box = ts.dimensions[:3] / 10
            xyz = universe.atoms.positions[water_index] / 10

            def to_half(xyz_nm):
                offset = xyz_nm - np.array([*center, box[2] / 2])
                offset -= box * np.rint(offset / box)
                inside = ((np.abs(offset[:, 2]) < SLAB_NM / 2)
                          & (np.linalg.norm(offset[:, :2], axis=1) < radius))
                return inside, offset[inside] + np.array([*center, SLAB_NM / 2])

            mask, oxygen = to_half(xyz[:, 0])
            geometry = xyz[mask] - xyz[mask, :1]
            geometry -= box * np.rint(geometry / box)
            water = oxygen[:, None, :] + geometry
            ion_positions = tuple(to_half(group.positions / 10)[1] for group in ions)
            samples.append((float(ts.time), water, ion_positions))
    return samples


def pack_halves(samples, water_count, pair_count, carbon, box, seed):
    rng = np.random.default_rng(seed)
    water_half = (water_count // 2, water_count - water_count // 2)
    pair_half = (pair_count // 2, pair_count - pair_count // 2)
    wall = cKDTree(carbon % box, boxsize=box)
    packed = []
    for half, (n_water, n_ion) in enumerate(zip(water_half, pair_half)):
        candidates = []
        for time, waters, ions in samples:
            if len(waters) < n_water or any(len(group) < n_ion for group in ions):
                continue
            shift = np.array([0, 0, half * SLAB_NM])
            w = waters[rng.choice(len(waters), n_water, replace=False)] + shift
            chosen = tuple(group[rng.choice(len(group), n_ion, replace=False)] + shift for group in ions)
            # Keep the ion and water coordinates from the same reference frame in each half.
            if wall.query(w[:, 0] % box)[0].min() < 0.235:
                continue
            sites = np.vstack((w[:, 0], *chosen)) % box
            candidates.append((time, w, chosen, sites, cKDTree(sites, boxsize=box)))
        packed.append(candidates)
    best = None
    best_clearance = 0.0
    for left in packed[0]:
        for right in packed[1]:
            if left[0] == right[0]:
                continue
            clearance = float(left[4].query(right[3])[0].min())
            if clearance > best_clearance:
                best_clearance = clearance
                best = (left, right)
    if best is None or best_clearance < 0.222:
        raise ValueError("Could not find two reference snapshots with sufficient periodic seam clearance.")
    left, right = best
    return (np.concatenate((left[1], right[1])),
            tuple(np.concatenate((a, b)) for a, b in zip(left[2], right[2])),
            [left[0], right[0]], best_clearance)


def write_inputs(output, reference, label, carbon, water, ions, box, seed):
    pair_count = len(ions[0])
    if len(ions[1]) != pair_count:
        raise ValueError("Na and Cl counts must match.")
    atom_lines = []

    def add_atoms(resid, resname, names, positions):
        for name, (x, y, z) in zip(names, positions):
            atom_lines.append(f"{resid:5d}{resname:<5}{name:>5}{len(atom_lines) + 1:5d}"
                              f"{x:8.3f}{y:8.3f}{z:8.3f}\n")

    add_atoms(1, "CNT", ["C"] * len(carbon), carbon)
    resid = 1
    for molecule in water:
        resid += 1
        add_atoms(resid, "SOL", ("OW", "HW1", "HW2"), molecule)
    for name, positions in zip(ION_NAMES, ions):
        for position in positions:
            resid += 1
            add_atoms(resid, name, (name,), (position,))

    title = f"Periodic 8 nm CNT(10,10), {label} reservoir reference, {pair_count} NaCl pairs"
    (output / "out.gro").write_text(f"{title}\n{len(atom_lines):5d}\n" + "".join(atom_lines)
                                   + "".join(f"{value:12.5f}" for value in box) + "\n")
    top = (reference / "topol.top").read_text().split("[ system ]", maxsplit=1)[0]
    molecules = f"HCS         1\nSOL         {len(water)}\n"
    if pair_count:
        molecules += f"Na          {pair_count}\nCl          {pair_count}\n"
    (output / "topol.top").write_text(top + f"[ system ]\n{title}\n\n[ molecules ]\n" + molecules)
    copyfile(TEMPLATE / "honeycombstructure.itp", output / "honeycombstructure.itp")
    copyfile(reference / "spce.itp", output / "spce.itp")
    first_fluid = len(carbon) + 1
    last_water = len(carbon) + 3 * len(water)
    groups = {"System": (1, len(atom_lines)), "HCS": (1, len(carbon)),
              "Water": (first_fluid, last_water), "Water_Na_Cl": (first_fluid, len(atom_lines))}
    if pair_count:
        groups["Na"] = (last_water + 1, last_water + pair_count)
        groups["Cl"] = (last_water + pair_count + 1, len(atom_lines))
    with (output / "index.ndx").open("w") as handle:
        for name, (first, last) in groups.items():
            handle.write(f"[ {name} ]\n")
            for start in range(first, last + 1, 15):
                handle.write(" ".join(map(str, range(start, min(start + 15, last + 1)))) + "\n")

    (output / "EM").mkdir()
    copyfile(TEMPLATE / "EM/em.mdp", output / "EM/em.mdp")
    (output / "NVT_pme09").mkdir()
    nvt = (TEMPLATE / "NVT_pme09/nvt.mdp").read_text().splitlines(keepends=True)
    nvt[:2] = [f"; Reservoir-free CNT(10,10), {label} NaCl reservoir reference.\n",
               "; Fixed loading and volume, with the original solution force field.\n"]
    mdp = "".join(nvt).replace("HCS Water\n", "HCS Water_Na_Cl\n").replace("101008", str(seed))
    mdp = mdp.replace("nstxout-compressed   = 1000\n", "nstxout-compressed   = 1000\nnstvout              = 2\n")
    (output / "NVT_pme09/nvt.mdp").write_text(mdp)
    (output / "analyze.py").symlink_to("../analyze_cnt10_saltwater.py")


def build_system(label):
    reference = NPT_ROOT / f"cnt_10_10/NaCl_{label}_no_distance_seed17"
    output = ROOT / f"cnt_10_10_NaCl_{label.replace('.', 'p')}_periodic_8nm"
    if output.exists():
        raise FileExistsError(output)
    w = reference_row(NPT_ROOT / "saltwater_water_C_D_ratios_300_500ns/saltwater_water_Cw_Dw_ratios_300_500ns.csv", label)
    s = reference_row(NPT_ROOT / "saltwater_ion_C_D_ratios_300_500ns/saltwater_Csalt_DNa_DCl_ratios_300_500ns.csv", label)
    carbon, box = build_wall()
    radius = float(w["CNT_radius_nm"])
    volume = float(np.pi * radius ** 2 * box[2])
    count_per_molar = AVOGADRO_CONVERSION * volume
    c_water = float(w["Cw_CNT_M"])
    c_salt = float(s["Csalt_CNT_M"])
    water_count, pair_count = (round(value * count_per_molar) for value in (c_water, c_salt))
    seed = 101_008 + round(1000 * float(label[:-1]))
    center = carbon[:, :2].mean(axis=0)
    samples = snapshot_samples(reference, center, radius, pair_count)
    water, ions, times, clearance = pack_halves(samples, water_count, pair_count, carbon, box, seed)
    if len(water) != water_count or any(len(group) != pair_count for group in ions):
        raise ValueError("The packed system does not match the fixed loading.")
    setup = {
        "reference": str(reference.relative_to(NPT_ROOT.parent)),
        "reference_analysis_window_ns": [300, 500],
        "nominal_reference_NaCl": label,
        "reference_Csalt_bulk_M": float(s["Csalt_bulk_M"]),
        "reference_Csalt_CNT_M": c_salt,
        "reference_Cw_CNT_M": c_water,
        "reference_Cw_bulk_M": float(w["Cw_bulk_M"]),
        "reference_C_ratio": float(w["Cw_CNT_over_Cw_bulk"]),
        "reference_Dz_1e-9_m2_s": float(w["Dz_water_CNT_1e-9_m2_per_s"]),
        "reference_bulk_Dxy_1e-9_m2_s": float(w["Dxy_water_bulk_1e-9_m2_per_s"]),
        "reference_D_ratio": float(w["Dz_CNT_over_Dxy_bulk"]),
        "reference_central_4nm_water_count": c_water * count_per_molar / 2,
        "reference_central_4nm_NaCl_equivalent_count": c_salt * count_per_molar / 2,
        "reference_ions": {name: {"C_CNT_M": float(s[f"C{name}_CNT_M"]),
                                  "C_bulk_M": float(s[f"C{name}_bulk_M"]),
                                  "Dxy_bulk_1e-9_m2_s": float(s[f"Dxy_{name}_bulk_1e-9_m2_per_s"])}
                           for name in ION_NAMES},
        "box_nm": box.tolist(),
        "geometric_volume_nm3": volume,
        "radius_nm_for_normalization": radius,
        "carbon_atoms": len(carbon),
        "water_molecules": water_count,
        "NaCl_pairs": pair_count,
        "initial_NaCl_CNT_M": pair_count / count_per_molar,
        "initial_snapshot_times_ps": times,
        "initial_min_inter_half_heavy_atom_distance_nm": clearance,
        "velocity_seed": seed,
    }
    with TemporaryDirectory(prefix=".cnt10_salt_", dir=ROOT) as temp:
        stage = Path(temp) / output.name
        stage.mkdir()
        write_inputs(stage, reference, label, carbon, water, ions, box, seed)
        (stage / "setup.json").write_text(json.dumps(setup, indent=2) + "\n")
        stage.rename(output)
    print(f"{label}: {water_count} water, {pair_count} NaCl pairs, min seam distance {clearance:.3f} nm",
          flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("concentration", choices=CONCENTRATIONS)
    build_system(parser.parse_args().concentration)
