# Water and NaCl in carbon nanotubes

This repository contains GROMACS inputs, Python analysis scripts and simulation results for **pure water and aqueous sodium chloride (NaCl) in carbon nanotubes (CNTs)**. We study how tube radius affects water structure, water uptake and axial diffusion. In salt solutions, we also measure how many ions enter the tube and how their collective motion contributes to electrical conductivity.

[Features](#features) · [Getting started](#getting-started) · [Choose a system](#choose-a-system) · [Water layers and state](#water-layers-and-state) · [Explore the data](#explore-the-data) · [Transport analysis](#transport-analysis) · [Simulation files](#simulation-files)

## Features

- Compare pure water and NaCl solutions across eight armchair CNT radii.
- Measure water and ion concentrations in the channel and reservoirs, and examine radial water profiles and deficit lengths.
- Compare water self-diffusion from mean squared displacement (MSD) and velocity autocorrelation functions (VACFs).
- Calculate axial Na⁺ and Cl⁻ self-diffusion and compare Green–Kubo and Nernst–Einstein conductivities.
- Use seven independent bulk simulations to study the concentration dependence of transport without carbon walls.

## Getting started

To explore the tables, clone the repository and run the [Python example](#explore-the-data) from its root. Only Python 3.8 or later is needed for the example.

```bash
git clone https://github.com/YINGYING679/cnt-water-nacl-md.git
cd cnt-water-nacl-md
```

To work with the numerical analysis and plotting scripts, create a Python environment with the core dependencies.

```bash
python3 -m venv .venv
source .venv/bin/activate
python -m pip install numpy scipy matplotlib
```

The [reservoir setup script](scripts/pure_water/setup_additional_pure_water_cnts.py) also imports the external `gmx_builder.modules.honeycomb_structure` module. The archived job scripts target a Slurm cluster. See [Simulation files](#simulation-files) for inputs and dependencies before launching jobs.

## Choose a system

![Two reservoirs joined by a CNT, a CNT that repeats along its axis, and a cubic bulk cell](docs/figures/systems.svg)

*Figure 1. Simulation geometries used for both fluids. Source — project [reservoir inputs](CNT_NPT_reserivoir/) and [periodic and bulk inputs](CNT_NVT_reservoir_free/). Schematic sections are not to scale.*


| Research question | Geometry | Coverage | Start here |
|---|---|---|---|
| How does tube radius affect water and salt uptake? | Open CNT with two reservoirs, NPT | Eight radii | [Water partitioning](results/pure_water/concentration_comparison_i6_i40.csv) · [Ion concentrations](results/nacl/ion_concentration_comparison_i6_i40.csv) |
| How does confinement affect motion along the tube? | Periodic 8 nm CNT, NVT | Five radii, 35 systems | [Water diffusion](CNT_NVT_reservoir_free/pure_water/pure_water_GK_MSD_10ns.csv) · [Ion transport](CNT_NVT_reservoir_free/saltwater_NaCl/transport_compare.csv) |
| How do these properties vary in bulk solution? | Fully periodic cubic box, NVT production | Pure water and six NaCl solutions | [Bulk reference table](CNT_NVT_reservoir_free/bulk_reference/bulk_GK.csv) |

The six nominal NaCl concentrations are 0.2, 1, 2, 3, 4 and 5 M.

### 1. CNT with two reservoirs

**Armchair CNTs (i, i)** · `i = 6, 8, 9, 10, 12, 22, 30, 40`

Water can enter and leave through either end of the tube. For pure water, the channel and reservoirs contain only water molecules. In the NaCl series, both species of ion can also exchange with the reservoirs. Comparing the channel concentration with the reservoir concentration gives the partition ratio for each species.

<p align="center">
  <img src="docs/figures/cnt22-reservoirs.png" width="740" alt="A (22,22) nanotube connects two aqueous NaCl reservoirs. Arrows mark the channel diameter, radius, length and reservoir lengths.">
</p>

*Figure 2. Representative (22,22) CNT with nominal 5 M NaCl. The pure-water model uses the same channel and reservoir layout, so only the salt solution is shown here. Source — NPT snapshot `npt_20ns_to_500ns.part0002.gro`, seed 17.*

The tube axis runs along z. Carbon is teal, oxygen red, hydrogen light gray, sodium blue and chloride green. The arrows mark the tube diameter, radius and length and the length of each reservoir.

[Pure-water setup](scripts/pure_water/setup_additional_pure_water_cnts.py) · [NaCl inputs](CNT_NPT_reserivoir/nacl/) · [Ion partitioning analysis](scripts/nacl/analyze_new_radius_ion_partition_concentrations.py)

### 2. Periodic CNTs

**Armchair CNTs (i, i)** · `i = 10, 12, 22, 30, 40`

The periodic models omit both reservoirs. Water and ions cross the periodic boundary along the tube axis. Each cell has a fixed number of particles, so the concentration inside the tube can differ substantially from the reservoir label.

| Pure water · (10,10) | Aqueous NaCl · (22,22) |
|:---:|:---:|
| ![Water inside a narrow periodic nanotube](CNT_NVT_reservoir_free/pure_water/cnt_10_10_periodic_8nm/NVT_pme09/cnt10_teal.png) | ![Water, sodium and chloride inside a wider periodic nanotube](CNT_NVT_reservoir_free/saltwater_NaCl/cnt_22_22_NaCl_5M_periodic_8nm/NVT_pme09/cnt22_5M.png) |
| [183 water molecules](CNT_NVT_reservoir_free/pure_water/cnt_10_10_periodic_8nm/NVT_pme09/nvt.gro) | [1,283 water molecules and 86 NaCl pairs](CNT_NVT_reservoir_free/saltwater_NaCl/cnt_22_22_NaCl_5M_periodic_8nm/NVT_pme09/nvt.gro) |

*Figure 3. Representative 10 ns NVT snapshots. Sources — the two linked `nvt.gro` files above. The examples illustrate different tube radii and compositions. To isolate the effect of salt, compare systems at the same radius.*

[Pure-water structures](CNT_NVT_reservoir_free/pure_water/build_additional_periodic_8nm.py) · [NaCl placement](CNT_NVT_reservoir_free/saltwater_NaCl/build_cnt10_saltwater_8nm.py) · [Additional radii](CNT_NVT_reservoir_free/saltwater_NaCl/build_series.py)

### 3. Independent bulk solutions

Each cubic box contains pure water or one NaCl solution. The pure-water box contains 3,000 water molecules. The salt boxes contain 11, 55, 110, 165, 220 or 274 NaCl pairs. The equilibrated box volume determines the actual molarity. For example, the nominal 5 M bulk box contains 5.520 M NaCl.

Read `Cw_M` and `Csalt_M` in the bulk table for water and salt molarities. When comparing transport at a specified salt concentration, use the measured concentrations to identify the two bracketing bulk states. Pure water supplies the zero-salt reference for water diffusion only.

[Box preparation](CNT_NVT_reservoir_free/bulk_reference/build.py) · [Production workflow](CNT_NVT_reservoir_free/bulk_reference/run_bulk.sh) · [Reference values](CNT_NVT_reservoir_free/bulk_reference/bulk_GK.csv)

## Water layers and state

Looking down the tube axis, a single file of water appears as one central dot. Wider tubes accommodate cylindrical shells. In the widest tubes, water near the wall remains layered while the core becomes bulk-like.

![Six schematic cross-sections showing pure water from a single file at i = 6 to a bulk-like core with wall layers at i = 30 and 40](docs/figures/water-layers.svg)

*Figure 4. Pure-water cross-sections based on the [layer classifications](scripts/pure_water/summarize_pure_water_phase_state_i6_i40.py). Dots illustrate the arrangement of water, not measured molecule counts.*

![Water state screening by tube radius for pure water and six nominal NaCl concentrations](docs/figures/water-states.png)

*Figure 5. [Maximum static structure factors and screening labels](results/water-states.csv) for the selected water layer in the central 4 nm of each CNT, measured over 300–500 ns.*

The empirical threshold $S_{\max} \geq 2.85$ classifies the selected layer as crystal/solid-like for **i = 6, 8 and 9**. The other five radii fall below the threshold and are classified as liquid. The labels agree across pure water and all six nominal salt concentrations at each radius. A liquid can still form radial layers, as illustrated by the (12,12) CNT.

## Explore the data

Run this example from the repository root to read the saltwater system in Figure 3.

```python
import csv
from pathlib import Path

table = Path("CNT_NVT_reservoir_free/saltwater_NaCl/transport_compare.csv")
with table.open(newline="") as stream:
    row = next(r for r in csv.DictReader(stream)
               if int(r["i"]) == 22 and float(r["nominal_M"]) == 5)

print(f"Full-tube concentration = {float(row['full_tube_M']):.3f} M")
print(f"Green–Kubo conductivity = {float(row['sigma_GK']):.2f} S/m")
print(f"Nernst–Einstein conductivity = {float(row['sigma_NE']):.2f} S/m")
```

The **5 M** reservoir label corresponds to **2.554 M** averaged over the full periodic tube. The Green–Kubo conductivity is **7.38 S/m**, about 38% below the Nernst–Einstein estimate of **11.85 S/m**. In this system, correlations between distinct ions reduce the net charge transport predicted from self-diffusion alone.

Four periodic cells contain no ions, including (10,10) at 0.2, 1 and 2 M and (12,12) at 0.2 M. These cells have no ionic self-diffusion estimate. Check the `pairs` column before interpreting results from cells with only one or two pairs.

## Transport analysis

The 10 ns NVT production runs use a 2 fs time step. Velocities are saved every 4 fs in periodic CNTs and every 20 fs in bulk. CNT transport is measured along z. Bulk values average over all three Cartesian directions.

![Six plots for the (22,22) CNT showing chloride velocity correlations, collective ionic current correlations, normalized curves and running transport integrals](CNT_NVT_reservoir_free/saltwater_NaCl/gk18/i22_Cl_CACF.png)

*Figure 6. Representative (22,22) CNT at six nominal NaCl concentrations. Source — [correlation data and plotting code](CNT_NVT_reservoir_free/saltwater_NaCl/gk18/).*

The left column follows individual chloride ions. The right column follows the collective charge current of sodium and chloride. From top to bottom, the panels show the correlation functions, their normalized forms and the running Green–Kubo integrals. The shaded interval marks 10–20 ps of correlation lag.

### Reading the output

| Quantity | Calculation | Units |
|---|---|---|
| Water self-diffusion | Integrate the water center-of-mass VACF or fit the long-time MSD | 10⁻⁹ m²/s |
| Ion self-diffusion | Integrate the individual ion VACFs separately for Na⁺ and Cl⁻ | 10⁻⁹ m²/s |
| Green–Kubo conductivity | Sum the charge-weighted ion velocities first, then integrate the current autocorrelation function (CACF) | S/m |
| Nernst–Einstein conductivity | Combine ion concentrations and self-diffusion coefficients without cross-correlations | S/m |

The [analysis script for Figure 6](CNT_NVT_reservoir_free/saltwater_NaCl/gk18/analyze.py) splits each 10 ns trajectory into ten 1 ns blocks. It averages each running integral over 10–20 ps and reports the mean and standard error across blocks. Inspect the running integrals for a plateau before interpreting the estimates.

[All five CNTs (PDF)](CNT_NVT_reservoir_free/saltwater_NaCl/CNT_Cl_CACF_all.pdf) · [Water and sodium in (22,22)](CNT_NVT_reservoir_free/saltwater_NaCl/gk18/i22_water_Na.png) · [Bulk analysis code](CNT_NVT_reservoir_free/bulk_reference/bulk_gk.py)

## Simulation files

- **Reservoir systems** — [GROMACS inputs](CNT_NPT_reserivoir/), [configuration coverage](docs/config-coverage.tsv), [pure water scripts](scripts/pure_water/) and [NaCl scripts](scripts/nacl/).
- **Periodic systems** — [Pure water](CNT_NVT_reservoir_free/pure_water/) and [NaCl solutions](CNT_NVT_reservoir_free/saltwater_NaCl/). The salt analysis folders group (10,10) in `gk10`, (12,12), (22,22) and (30,30) in `gk18`, and (40,40) in `gk40`.
- **Bulk systems** — [Box preparation, run scripts and analysis](CNT_NVT_reservoir_free/bulk_reference/).
- **Provenance** — [Methods](docs/methods/README.md), [input manifest](docs/source-manifest.tsv) and [results manifest](results/source-manifest.tsv).

The CSV files and figures can be inspected without GROMACS. Reproducing simulations requires GROMACS and the force-field files referenced by each topology. Raw trajectories and checkpoints are stored separately. Before running archived scripts, review cluster paths, Slurm settings and output destinations. Some setup scripts overwrite existing files.

## Related work

[NanoFluidBuilder](https://github.com/Haoyuan888/NanoFluidBuilder) by Haoyuan builds molecular models of carbon nanotubes and slit pores with or without reservoirs. Its geometry guide inspired Figure 1.
