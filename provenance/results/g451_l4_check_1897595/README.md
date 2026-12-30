# Native ΛCDM restart of G451 on 8 and 32 MPI ranks

The [eight-rank run](../g451_l4_8_1897531/) and the [32-rank run](../g451_l4_32_1897532/) read the same original G451 file at step 572 and redshift 58.832. Both used the [same reader](../g451_live_build_l_1897471/), initial state, physics, refinement criteria and output schedule. Only the eight-rank run reused the saved Hilbert partition. The [32-rank log](restore32.txt) shows that the native HDF5 reader verified the writer's stellar data, rebuilt the partition and redistributed particles before advancing the gas. Both runs reached step 576 at redshift 58.617. They tested restart behavior over four updates, with no change to the redshift reached by the production chain.

## What failed originally

The [ΛCDM reader](../g451_direct_1897120/README.md) required the old domains. Its source identity check also compared the MPI count in the file against the reader size. The corrected code validates that count against the writer size recorded in the HDF5 header. An [earlier conversion](../g451_rank_changes_1896170/README.md) lost the sign of black hole cloud IDs in a separate small test. Neither of these G451 runs used a converted file. We also checked the [inventory of repeated tree visits](../g451_visit_diff_1897017/README.md), the [text header](../g451_l4_32_1897532/header.json) and the [restart validation script](../g451_rank_overlap_1897830/README.md).

## Time at this epoch

The [Slurm records](slurm.psv) cover the whole jobs. The [eight-rank history](history8.json) and [32-rank history](history32.json) measure the coarse updates. Both allocations used shared nodes.

| Quantity | 8 ranks | 32 ranks |
| --- | ---: | ---: |
| Nodes used | 2 | 5 |
| Queue delay | 8 s | 4,788 s |
| First update | 213.34 s | 84.33 s |
| Next three updates | 206.78, 206.84, 206.62 s | 73.14, 72.97, 73.05 s |
| Mean after the first update | 206.75 s | 73.05 s |
| Whole job including I/O and checks | 1,070 s | 451 s |
| Largest sampled memory per rank | 5.44 GiB | 4.17 GiB |

The larger allocation advanced 2.83 times faster after startup and used 41.3 per cent more core hours over the same three updates. Across the whole four-step job the speedup was 2.37. The [eight-rank timers](timers8.txt) and [32-rank timers](timers32.txt) show where scaling varies. For example, mean Godunov time fell from 217.45 to 55.52 s, whereas time for the reverse exchange of ghost cells fell from 75.83 to 51.09 s. The largest cooling time on a single rank rose from 15.50 to 78.59 s. These are cumulative timers. They do not identify the cause of the imbalance.

With the actual queue delays, the four updates took 1,078 and 5,239 seconds from submission. For a single longer job with the same startup and one output, add the mean time per subsequent update times the number of steps beyond four. At these rates, the first integer step count for which 32 ranks would finish sooner is 36. At 100 updates the estimated times would be 5.81 and 3.40 hours. This estimate uses one pair of queue delays. The [QUMOND tests](../g451_q4_forecast_1897603/README.md) instead obtained 64 ranks before 16 ranks. Actual queue times, the evolving mesh and the onset of stellar feedback can change the comparison.

## Agreement after four updates

The [spatial check](../../tools/g451_l4_check.py) aligned the AMR grids by level and integer coordinates. The two layouts placed 6,824,932 octs at different file offsets. All refinement flags matched. Each original dark matter ID occurred exactly once in both files. All 51,043,042 masses agreed by ID, and no particle changed its stored level. The two files contained zero stars and zero black holes.

| Quantity | Full box | Zoom selection |
| --- | ---: | ---: |
| Leaf cells | 52,667,847 | 30,824,015 |
| Relative L₂ difference in gas velocity | 4.53 × 10⁻¹¹ | 9.14 × 10⁻¹¹ |
| Relative L₂ difference in acceleration | 7.40 × 10⁻⁹ | 1.56 × 10⁻⁸ |
| Maximum local fractional difference in acceleration | 5.45 × 10⁻⁶ | 7.45 × 10⁻⁷ |
| Dark matter particles | 51,043,042 | 32,763,848 |
| Relative L₂ difference in particle velocity | 1.30 × 10⁻¹⁰ | 9.05 × 10⁻¹¹ |
| Maximum position offset in box lengths | 9.12 × 10⁻¹⁴ | 3.24 × 10⁻¹⁴ |

The [gas comparison](cells.json) weights leaves by volume. The gas selection uses a tracer fraction above one half. The [particle comparison](particles.json) uses all particles at the minimum mass for the second column of measurements. Neither selection measures membership in a formed galaxy. All positions use the shortest distance in the periodic box. The [history check](comparison.json) found no repeated slots in the merged particle lists at the AGN calls. During cooling, the number of repeat visits differed by 23,207 to 23,226 between the two layouts. The check tests particle states separately from this traversal count.

## Operational scope

These measurements support a native change from 8 to 32 ranks in this pre-stellar state. The [corresponding QUMOND measurement](../g451_q4_check_1897349/) supports a change from 16 to 64 ranks in a different pre-stellar snapshot. They do not measure late-time performance, the convergence of a rotation curve, or a cosmological run with black holes. The [two-body test](../g451_qbh_pair_1898299/) used a separate small QUMOND control. Keep the source, particle and epoch checks on each future restart. The [queued continuations](../g451_q4_forecast_1897603/continuations.txt) have pinned scripts and binaries. Changing only the task count in Slurm would leave their original restart policy in place.

The [storage manifest](cleanup.json) lists only the two test outputs at step 576. It excludes the shared input at step 572 and all production files. Verify the compact results with `sha256sum --strict -c grammar.sha256 evidence.sha256` in this directory and `sha256sum --strict -c grammar.sha256` in each run directory.
