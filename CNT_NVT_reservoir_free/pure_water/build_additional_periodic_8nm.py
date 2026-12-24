#!/usr/bin/env python3
"""Prepare additional reservoir-free CNTs from the existing pure-water NPT series."""

import argparse
import json
import sys
from pathlib import Path
from shutil import copyfile
from tempfile import TemporaryDirectory

import numpy as np
from scipy.spatial import cKDTree


ROOT = Path(__file__).resolve().parent
TEMPLATE = ROOT / "cnt_10_10_periodic_8nm"
NPT_ROOT = ROOT.parents[1] / "CNT_NPT"
SIZES = (12, 22, 30, 40)
sys.path.insert(0, str(TEMPLATE))
import build as template


def repair_close_contacts(water, carbon, center, radius, box, seed):
    """Translate individual rigid waters only where a close contact needs repair."""
    rng = np.random.default_rng(seed)
    directions = rng.normal(size=(1024, 3))
    directions /= np.linalg.norm(directions, axis=1)[:, None]
    offsets = (np.linspace(0.02, 0.30, 15)[:, None, None] * directions).reshape(-1, 3)
    wall = cKDTree(carbon % box, boxsize=box)
    oxygen = water[:, 0].copy()
    moved = set()
    for _ in range(len(oxygen)):
        tree = cKDTree(oxygen % box, boxsize=box)
        pairs = tree.query_pairs(0.222, output_type="ndarray")
        wall_contacts = np.flatnonzero(wall.query(oxygen % box)[0] < 0.232)
        if not len(pairs) and not len(wall_contacts):
            return len(moved)
        if len(pairs):
            differences = oxygen[pairs[:, 0]] - oxygen[pairs[:, 1]]
            differences -= box * np.rint(differences / box)
            pairs = pairs[np.argsort(np.linalg.norm(differences, axis=1))]
        for index in dict.fromkeys(np.concatenate((wall_contacts, pairs.ravel()))):
            trial = (oxygen[index] + offsets) % box
            distances, nearest = tree.query(trial, k=2)
            water_clearance = np.where(nearest[:, 0] == index, distances[:, 1], distances[:, 0])
            accepted = np.flatnonzero(
                (water_clearance >= 0.240)
                & (wall.query(trial)[0] >= 0.245)
                & (np.linalg.norm(trial[:, :2] - center, axis=1) < radius)
            )
            if len(accepted):
                offset = offsets[accepted[0]]
                water[index] += offset
                oxygen[index] += offset
                moved.add(int(index))
                break
        else:
            raise ValueError("Could not remove short contacts using local rigid-water translations.")
    raise ValueError("Exceeded the number of short-contact repair iterations.")


def build_one(index):
    name = f"cnt_{index}_{index}"
    reference = NPT_ROOT / name
    output = ROOT / f"{name}_periodic_8nm"
    if output.exists():
        raise FileExistsError(output)
    concentration = template.load_reference_row(
        NPT_ROOT / "pure_water_deficit_length_i6_i30/pure_water_ratio_simple_state_summary_i6_i40.csv", index
    )
    diffusion = template.load_reference_row(
        NPT_ROOT / "pure_water_diffusion_i6_i30/pure_water_Dparallel_over_Dbulkxy_i6_i40.csv", index
    )
    radius = float(concentration["radius_nm"])
    c_water = float(concentration["Cw_CNT_M"])
    d_bulk = float(diffusion["Dbulk_xy_reservoir_1e-9_m2_per_s"])
    d_cnt = float(diffusion["Dparallel_CNT_1e-9_m2_per_s"])
    volume = np.pi * radius ** 2 * template.LZ_NM
    reference_count = c_water * template.AVOGADRO_CONVERSION * volume / 2
    seed = 10100 * index + 8
    carbon, box = template.build_wall(reference, index)
    center = carbon[:, :2].mean(axis=0)
    source = reference / "NPT/continue_20ns_to_500ns/npt_20ns_to_500ns.part0002"
    samples = template.sample_water_snapshots(center, radius, box, source)
    clearance, left_time, right_time, water = template.pack_water(
        samples, round(2 * reference_count), box, seed=seed, min_clearance=0.0
    )
    moved = repair_close_contacts(water, carbon, center, radius, box, seed)
    # Check the same coordinate precision that will be written into GRO.
    oxygen = np.round(water[:, 0], 3) % box
    min_oo = float(cKDTree(oxygen, boxsize=box).query(oxygen, k=2)[0][:, 1].min())
    min_co = float(cKDTree(np.round(carbon, 3) % box, boxsize=box).query(oxygen)[0].min())
    if min_oo < 0.22 or min_co < 0.23 or not np.isfinite(water).all():
        raise ValueError(f"Invalid starting geometry for CNT({index},{index}).")
    setup = {
        "reference": f"CNT_NPT/{name}, reservoir, central 4.0 nm, 300–500 ns",
        "reference_Cw_CNT_M": c_water,
        "reference_Cw_bulk_M": float(concentration["Cw_bulk_M"]),
        "reference_C_ratio": float(concentration["Cw_CNT_over_Cw_bulk"]),
        "reference_Dz_1e-9_m2_s": d_cnt,
        "reference_bulk_Dxy_1e-9_m2_s": d_bulk,
        "reference_D_ratio": d_cnt / d_bulk,
        "reference_central_4nm_count_from_density": reference_count,
        "box_nm": box.tolist(),
        "carbon_atoms": len(carbon),
        "water_molecules": len(water),
        "radius_nm_for_normalization": radius,
        "geometric_volume_nm3": volume,
        "initial_Cw_CNT_M": len(water) / (template.AVOGADRO_CONVERSION * volume),
        "axial_repeat_units": template.RING_COUNT // 2,
        "initial_water_snapshot_times_ps": [left_time, right_time],
        "initial_min_inter_half_OO_before_repair_nm": clearance,
        "initial_water_molecules_translated_for_clearance": moved,
        "initial_min_OO_nm": min_oo,
        "initial_min_C_OW_nm": min_co,
    }
    with TemporaryDirectory(prefix=f".{name}_", dir=ROOT) as temp:
        stage = Path(temp) / output.name
        stage.mkdir()
        template.write_system(carbon, water, box, stage, reference, index)
        (stage / "setup.json").write_text(json.dumps(setup, indent=2) + "\n")
        (stage / "analyze.py").symlink_to(f"../{TEMPLATE.name}/analyze.py")
        (stage / "EM").mkdir()
        copyfile(TEMPLATE / "EM/em.mdp", stage / "EM/em.mdp")
        nvt_dir = stage / "NVT_pme09"
        nvt_dir.mkdir()
        nvt_mdp = (TEMPLATE / "NVT_pme09/nvt.mdp").read_text()
        nvt_mdp = nvt_mdp.replace("CNT(10,10)", f"CNT({index},{index})").replace("101008", str(seed))
        (nvt_dir / "nvt.mdp").write_text(nvt_mdp)
        stage.rename(output)
    print(f"CNT({index},{index}): {len(water)} waters, {moved} translated, min O–O = {min_oo:.3f} nm", flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("index", type=int, choices=SIZES)
    build_one(parser.parse_args().index)
