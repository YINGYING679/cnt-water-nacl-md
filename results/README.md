# Water and NaCl partitioning in CNTs with reservoirs

The NPT series covers **8 pure-water systems and 48 NaCl systems**. The armchair CNT indices are 6, 8, 9, 10, 12, 22, 30 and 40. Each radius has six nominal NaCl concentrations (0.2, 1, 2, 3, 4 and 5 M).

## NaCl solutions

Each table below has one row per tube and nominal concentration. The concentration and surface deficit analyses cover 300–500 ns.

| Table | Systems | Contents |
|---|---:|---|
| [Initial composition](nacl/saltwater_system_composition_i6_i40.csv) · [Compact view](nacl/saltwater_system_composition_compact_i6_i40.md) | 48 | Whole-system water and NaCl counts and estimated mean salt concentration |
| [Ion concentrations](nacl/ion_concentration_comparison_i6_i40.csv) | 48 | Na⁺ and Cl⁻ concentrations in the CNT and reservoirs, with standard errors |
| [Water concentration and occupancy](nacl/water_C_N_central_4nm_i6_i40_300_500ns.csv) | 48 | Mean water count in the central 4 nm, channel and reservoir concentrations, and standard errors |
| [Surface deficit lengths](nacl/saltwater_surface_deficit_lengths_water_Na_Cl_i6_i40_300_500ns.csv) | 48 | Partition ratios, surface deficit lengths and sampling flags for water, Na⁺ and Cl⁻ |

**Why include (6,6)?** Neither Na⁺ nor Cl⁻ was observed in the sampled channel region in any of the four 50 ns blocks at any of the six concentrations. Both measured ion partition ratios are zero. The surface deficit length for each ion is therefore half the tube radius (0.20334 nm). Ionic self-diffusion cannot be estimated from these empty samples. Water occupancy is measured separately.

## Pure water

Each table covers all eight radii. See [water concentrations and partition ratios](pure_water/concentration_comparison_i6_i40.csv), [exclusion lengths](pure_water/pure_water_delta_ex_R_K_table_i6_i40_300_500ns.csv) and [surface deficit lengths](pure_water/pure_water_delta_theta_R_K_table_i6_i40_300_500ns.csv).

## Definitions

For each species, the partition ratio is $K=C_{\\mathrm{CNT}}/C_{\\mathrm{reservoir}}$. Concentrations are in mol/L (M). The CNT radius $R$ and both lengths are in nm. SEM denotes the standard error of the mean.

| Quantity | Definition |
|---|---|
| Exclusion length | $\\delta_{\\mathrm{ex}}=R(1-\\sqrt{K})$ |
| Surface deficit length | $\\delta_{\\Theta}=R(1-K)/2$ |

## Additional tables with narrower coverage

- The [detailed ion table](nacl/Na_Cl_deficit_lengths_i8_i40_300_500ns.csv) covers seven radii from (8,8) to (40,40) at six concentrations (42 rows). It includes both length definitions, uncertainty estimates and counts of blocks with ions. See also the wide tables for [exclusion lengths](nacl/Na_Cl_delta_ex_wide_table_i8_i40_300_500ns.csv) and [surface deficit lengths](nacl/Na_Cl_delta_theta_wide_table_i8_i40_300_500ns.csv).
- The [earlier water comparison](nacl/water_concentration_comparison_i6_i30.csv) covers indices 6, 8, 12, 22 and 30 (30 rows). It includes the water partition ratio and its SEM.

## Data sources

The [source manifest](source-manifest.tsv) records original paths, extraction steps and source SHA-256 checksums. The ion concentration table combines earlier summaries with separate analyses for indices 9, 10 and 40. See the [methods](../docs/methods/) for sampling conventions. The [periodic CNT and bulk transport results](../CNT_NVT_reservoir_free/) are maintained separately.
