# CNT simulations with reservoirs

The archive covers eight armchair CNTs with indices (6,6), (8,8), (9,9), (10,10), (12,12), (22,22), (30,30) and (40,40).

- [Pure water](pure_water/) includes one configuration per tube, for 8 systems.
- [NaCl solutions](nacl/) include six nominal concentrations per tube (0.2, 1, 2, 3, 4 and 5 M), for 48 systems.

For [(22,22) at 3 M](nacl/cnt_22_22/NaCl_3M_no_distance_seed18/), seed 18 supplied the NPT run through 500 ns. The earlier initialization failed during energy minimization and is excluded.

The [coverage table](../docs/config-coverage.tsv) lists archived parameters, topologies, force-field includes and manually prepared MDP inputs for each system. Some entries include test inputs. File availability alone does not establish run completion.

Check topology include paths and GROMACS compatibility before use. Coordinates, index files, external force fields, generated MDP files, trajectories, logs and checkpoints are outside this archive. See [processed results](../results/) for the concentration tables.
