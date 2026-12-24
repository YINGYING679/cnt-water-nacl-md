# Water and NaCl in carbon nanotubes

How much salt enters a carbon nanotube, and how freely do the ions move once inside? This repository pairs molecular dynamics simulations of **carbon nanotubes (CNTs) connected to reservoirs** with **periodic CNTs** and **independent bulk solutions**. The first geometry measures uptake. The other two let us compare transport under confinement and in bulk water.

[Choose a system](#choose-a-system) · [Explore the data](#explore-the-data) · [Transport analysis](#transport-analysis) · [Simulation files](#simulation-files)

<p align="center">
  <img src="docs/figures/cnt22-reservoirs.png" width="740" alt="A (22,22) nanotube connects two aqueous NaCl reservoirs. Arrows mark the channel diameter, radius, length and reservoir lengths.">
</p>

*An open (22,22) CNT connects two reservoirs at a nominal NaCl concentration of 5 M. The tube axis runs along z. Carbon is teal, oxygen red, hydrogen light gray, sodium blue and chloride green.*

## Choose a system

| Research question | Geometry | Coverage | Start here |
|---|---|---|---|
| How does tube radius affect water and salt uptake? | Open CNT with two reservoirs, NPT | Eight radii | [Water partitioning](results/pure_water/concentration_comparison_i6_i40.csv) · [Ion concentrations](results/nacl/ion_concentration_comparison_i6_i40.csv) |
| How does confinement affect motion along the tube? | Periodic 8 nm CNT, NVT | Five radii, 35 systems | [Water diffusion](CNT_NVT_reservoir_free/pure_water/pure_water_GK_MSD_10ns.csv) · [Ion transport](CNT_NVT_reservoir_free/saltwater_NaCl/transport_compare.csv) |
| How do these properties vary in bulk solution? | Fully periodic cubic box, NVT production | Pure water and six NaCl solutions | [Bulk reference table](CNT_NVT_reservoir_free/bulk_reference/bulk_GK.csv) |

The open systems use armchair tubes (n,n) with n = 6, 8, 9, 10, 12, 22, 30 and 40. The periodic series uses n = 10, 12, 22, 30 and 40. The six nominal NaCl concentrations are 0.2, 1, 2, 3, 4 and 5 M.

### Periodic CNTs

The periodic models omit both reservoirs. Water and ions cross the periodic boundary along the tube axis. Each cell has a fixed number of particles, so the concentration inside the tube can differ substantially from the reservoir label.

| Pure water · (10,10) | Aqueous NaCl · (22,22) |
|:---:|:---:|
| ![Water inside a narrow periodic nanotube](CNT_NVT_reservoir_free/pure_water/cnt_10_10_periodic_8nm/NVT_pme09/cnt10_teal.png) | ![Water, sodium and chloride inside a wider periodic nanotube](CNT_NVT_reservoir_free/saltwater_NaCl/cnt_22_22_NaCl_5M_periodic_8nm/NVT_pme09/cnt22_5M.png) |
| [183 water molecules](CNT_NVT_reservoir_free/pure_water/cnt_10_10_periodic_8nm/NVT_pme09/nvt.gro) | [1,283 water molecules and 86 NaCl pairs](CNT_NVT_reservoir_free/saltwater_NaCl/cnt_22_22_NaCl_5M_periodic_8nm/NVT_pme09/nvt.gro) |

## Explore the data

Clone the repository and read the row corresponding to the saltwater snapshot above. This example uses only the Python 3 standard library.

```bash
git clone https://github.com/YINGYING679/cnt-water-nacl-md.git
cd cnt-water-nacl-md
```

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

*The left column follows individual chloride ions. The right column follows the collective charge current of sodium and chloride. From top to bottom, the panels show the correlation functions, their normalized forms and the running Green–Kubo integrals. The shaded interval marks 10–20 ps of correlation lag.*

[All five CNTs (PDF)](CNT_NVT_reservoir_free/saltwater_NaCl/CNT_Cl_CACF_all.pdf) · [Water and sodium in (22,22)](CNT_NVT_reservoir_free/saltwater_NaCl/gk18/i22_water_Na.png) · [Bulk analysis code](CNT_NVT_reservoir_free/bulk_reference/bulk_gk.py)

## Simulation files

- **Reservoir systems** — [GROMACS inputs](CNT_NPT_reserivoir/), [configuration coverage](docs/config-coverage.tsv), [pure water scripts](scripts/pure_water/) and [NaCl scripts](scripts/nacl/).
- **Periodic systems** — [Pure water](CNT_NVT_reservoir_free/pure_water/) and [NaCl solutions](CNT_NVT_reservoir_free/saltwater_NaCl/). The salt analysis folders group (10,10) in `gk10`, (12,12), (22,22) and (30,30) in `gk18`, and (40,40) in `gk40`.
- **Bulk systems** — [Box preparation, run scripts and analysis](CNT_NVT_reservoir_free/bulk_reference/).
- **Provenance** — [Methods](docs/methods/README.md), [input manifest](docs/source-manifest.tsv) and [results manifest](results/source-manifest.tsv).

The CSV files and figures can be inspected without GROMACS. Reproducing simulations requires GROMACS and the force-field files referenced by each topology. Raw trajectories and checkpoints are stored separately. Before running archived scripts, review cluster paths, Slurm settings and output destinations. Some setup scripts overwrite existing files.

## Related work

[Haoyuan Quan and colleagues, *NanoFluidBuilder*](https://github.com/Haoyuan888/NanoFluidBuilder) provides tools for constructing slit pores and carbon nanotubes with and without reservoirs. Its geometry guide inspired the organization of this README.

For the corresponding transport methodology in graphene slits, see [Quan et al., *Electrolyte density, diffusivity and conductivity in graphene nanoconfinement predicted by separating interfacial from genuine confinement effects*](https://arxiv.org/abs/2609.35068).
