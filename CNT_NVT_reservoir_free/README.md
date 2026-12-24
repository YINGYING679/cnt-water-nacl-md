# Reservoir-free CNT transport simulations

The 8 nm periodic CNT models span (10,10), (12,12), (22,22), (30,30) and (40,40). Each radius has a pure water system and six nominal NaCl loadings. The nominal label denotes the reservoir reference. Actual occupancies are discrete.

- [Pure water MSD and Green–Kubo comparison](pure_water/pure_water_GK_MSD_10ns.csv)
- [Salt transport comparison](saltwater_NaCl/transport_compare.csv)
- [Chloride VACF and ionic CACF plots](saltwater_NaCl/CNT_Cl_CACF_all.pdf)
- [Independent bulk reference data](bulk_reference/bulk_GK.csv)

Salt analysis directories gk10, gk18 and gk40 cover indices 10, 12/22/30 and 40 respectively. Four systems contain no ions. Ionic self-diffusion is undefined for these systems. Treat estimates from one or two pairs with caution. The 10 ns pure water comparison table supersedes the older 5–10 ns CNT(10,10) summary.

This snapshot includes scripts, structures, parameters, processed data and figures. Raw trajectories, restart and energy files, compiled run inputs, temporary arrays, offsets, scheduler logs and local job state remain on the cluster. Adapt cluster paths, dependencies and scheduler settings before use. Some workflows require the separate reservoir project. Personal scheduler notification addresses have been removed.
