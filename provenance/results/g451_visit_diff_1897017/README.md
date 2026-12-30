# Why the G451 ΛCDM comparison failed at 32 MPI ranks

[Job 1896315](../g451_scale_l32_1896315/) finished its MPI integration. The subsequent comparison treated the number of visits to previously seen particle slots as a conserved quantity. It rejected each of the four updates. In the first update the 32-rank traversal counted 6,049 more repeat visits than the 8-rank traversal. We traced all 6,049 to the distribution of particle lists across the mesh. [Slurm](slurm.psv) still records the original failure.

## What the restart reads

The general reader has a path for a change in MPI size. The G451 ΛCDM build at `057190887` enables `RAR_POPIII_L_MPI`. That build [checks the file rank count](../../../patch/lagRamses/restore_hdf5.f90#L221-L233) and [restores saved Hilbert ownership](../../../patch/lagRamses/restore_hdf5.f90#L326-L349). Our 32-rank trial read a [redistributed copy](../g451_repack_1896246/layout.json) with the same physical state as the original 8-rank file. We did not test reading the unmodified 8-rank file directly on 32 ranks.

## Measuring the cause

The [diagnostic build](../g451_visit_build_1896968/) linked the original object files except for the inventory routine. We added a [read-only observation](../../tools/g451_visit.f90) after it. The [8-rank run](../g451_visit_1896993/policy.txt) and [32-rank run](../g451_visit_1896994/policy.txt) each advanced update 572 from redshift 58.832. Job 1897017 [matched each particle by ID](../../tools/g451_visit.py) at two stages. It also reproduced the original number of visits for each run.

When recursion returns from the finer levels, [merge_tree_fine](../../../patch/lagRamses/particle_tree.kjhan.f90#L858-L913) attaches each child list to its parent. The child head and length remain available until the next rebuild. At the coarse cooling call the [inventory](../../../patch/cuRamses/diag_eint.f90#L337-L375) walks active grids on all levels. A [seen flag](../../../patch/cuRamses/diag_eint.f90#L402-L431) prevents a second contribution to mass and increments a counter for each repeat. This counter is Fortran entry `nvar+9`, column 29 in a zero-based V1 record with 18 fluid variables.

| AMR level | Active list entries on 8 ranks | Reception list entries on 8 ranks | Active list entries on 32 ranks | Reception list entries on 32 ranks |
| ---: | ---: | ---: | ---: | ---: |
| 8 | 16,753,689 | 0 | 16,753,689 | 0 |
| 9 | 34,283,943 | 5,410 | 34,289,353 | 0 |
| 10 | 34,185,761 | 563 | 34,186,324 | 0 |
| 11 | 33,884,227 | 76 | 33,884,303 | 0 |
| 12 | 32,821,834 | 0 | 32,821,834 | 0 |

At every level, the sum of the two columns for each layout agrees exactly. In the 8-rank layout, 5,410 + 563 + 76 = 6,049 entries lay on reception grids, which the active traversal skips. Both traversals encountered every distinct ID. Consequently all 6,049 additional visits in the 32-rank run counted as repeats. The number of repeats rose from 100,886,412 to 100,892,461. The level lists differed for 5,543 IDs, since some particles appeared on more than one additional list. No particle appeared twice within the same level in either run.

The [per-ID comparison](comparison.json) covered 51,043,042 particles at each stage. Before the first AGN call, the positions modulo the box, velocities, masses and stored levels agreed exactly. At the coarse cooling call, masses and levels still agreed exactly. The largest difference in any periodic coordinate was 8.66 × 10⁻¹⁵ in box units. The norm of the velocity difference divided by the norm of the 8-rank velocities was 3.17 × 10⁻¹¹. These comparisons cover the specified points within one update. They do not establish agreement of later trajectories or of a resolved galaxy.

## Repair and regression

The [scaling comparison](../../tools/g451_scale.py) now checks all 33 fields at the merged list boundaries before and after the AGN call. It requires exactly 51,043,042 CDM particles, no repeated live slots and no broken links. It checks that cooling leaves the particle inventory and the traversal count unchanged within each run. Across layouts, it records the difference in post-cooling visits separately and keeps every physical comparison at its original tolerance.

[Job 1897071](../g451_list_test_1897071/tests.json) replayed the original four updates from the archived logs and passed the restart overlap. It rejected nine changes to private copies of those logs. The [measurements](../g451_list_test_1897071/comparison.json) still give 204.84 and 71.50 seconds per update, or a factor of 2.865, excluding the first update. The original Slurm result, queued scripts, production binaries and checkpoints are unchanged.

The [cleanup record](cleanup.txt) covers only the 80 temporary particle tables in the two diagnostic runs, totalling 13,067,018,752 bytes. Verify this directory with `sha256sum --strict -c artifacts.sha256` and the sibling job records with `sha256sum --strict -c grammar.sha256`.
