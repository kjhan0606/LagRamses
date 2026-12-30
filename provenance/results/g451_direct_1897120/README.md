# Reading an eight-rank G451 checkpoint directly on 32 ranks

The original G451 ΛCDM executable enforced the MPI size twice. The AMR reader required the saved Hilbert domains, and the stellar source record included the writer's MPI size. Our [earlier test](../g451_visit_diff_1897017/README.md) used a redistributed copy. Its failure came from an independent check of particle visits after cooling.

[Build 1897105](../g451_direct_build_1897105/) used the original G451 objects apart from the two sources changed in `20d73850b`. The reader checks the stellar record against the writer count in the file header. All recipe checks still apply. With `RAR_HDF5_PRESERVE_HILBERT=0` the periodic pre-stellar ΛCDM reader reconstructs Hilbert domains and sends dark matter particles to their spatial owners before constructing the tree. The default still requires the original layout in this build.

Job 1897120 read the [original file](policy.txt) at redshift 58.832. It checked the checkpoint digest and advanced step 572 with [unchanged physics](effective.nml). The [log](restore.txt) records the partition, particle exchange and forced load balance. The [comparison](comparison.json) covers the merged particle lists before and after the AGN routine, then the state before and after cooling. The simulation had no stars or black holes. All three layouts had 51,043,042 dark matter particles and 52,667,756 leaf cells after cooling.

| Reference at the end of step 572 | Relative gas mass difference | Relative gas energy difference | Relative tracer mass difference | Difference in repeated visits |
| --- | ---: | ---: | ---: | ---: |
| Original 8 ranks | +1.93e-14 | −6.11e-15 | +1.15e-13 | −23,226 |
| Repacked 32 ranks | +6.66e-15 | −6.11e-15 | +2.00e-15 | −29,275 |

The [comparison script](../../tools/g451_direct.py) tests the integrated quantities at the same tolerances as the four-step control. It checks that no slot occurs twice in the live particle lists. The last column counts visits across levels after the lists merge. That count depends on the partition.

The first update took 85.33 s after 35.35 s of initialization. Slurm recorded 190 s including input verification, the final gravity evaluation and postprocessing. This test measures one update and global quantities. It cannot establish sustained throughput, pointwise field agreement, restart safety with stars or sinks, or support for direct QUMOND repartition. Production jobs and checkpoints remain unchanged.

The separate [tree check](tree/tree.json) compared counts and aggregate fingerprints before and after both rebuilds across 32 ranks. Job 1897140 stopped because the default Python did not support the strict option to zip. Job 1897148 reran only the checker under the project interpreter and passed. This check does not compare individual particle IDs with the reference run.

Verify the job products with `sha256sum --strict -c grammar.sha256` in this directory and in the build directory. In the tree subdirectory use `sha256sum --strict -c artifacts.sha256`. The input and rank log manifests refer to the Grammar working directories.
