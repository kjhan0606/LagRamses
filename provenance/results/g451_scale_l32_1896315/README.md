# Time to evolve the same G451 gas on 8 and 32 ranks

The [first run script](../../tools/g451_first_step.sbatch) reused the ΛCDM and QUMOND binaries and rank counts from earlier gas tests. When restarting, the [batch script](../../tools/g451_resume.sbatch) selects the saved Hilbert ordering. With this option the [reader](../../../patch/lagRamses/restore_hdf5.f90#L326-L340) requires the MPI count to match the file. A [separate copy](../g451_repack_1896246/layout.json) of the ΛCDM checkpoint made it possible to run the same executable with 32 ranks.

## Measured time

On 30 December 2026 the [32-rank job](policy.txt) replayed steps 572 through 575 of ΛCDM job 1804836. Both started at redshift 58.832 and used one CPU per rank. The [comparison](comparison.json) excludes the first update from the rate. The next three updates span exactly the same expansion interval in the printed logs, Δ ln a = 0.002700443. Both simulations used the same physics. The [placements](slurm.psv) differed.

| MPI ranks | Nodes | Seconds for each update | Mean seconds after the first | Δ ln a per hour | Core hours after the first |
| ---: | ---: | --- | ---: | ---: | ---: |
| [8](baseline.json) | 4 | 210.54, 204.39, 205.16, 204.96 | 204.84 | 0.01582 | 1.366 |
| [32](trial.json) | 13 | 72.97, 71.45, 71.73, 71.32 | 71.50 | 0.04532 | 1.907 |

The larger run advanced 2.865 times faster and used 39.6% more core hours over these three updates. Including initialization through the fourth update gave a factor of 2.708. Neither ratio includes queue time. The sample spans the early gas phase. Later refinement and stellar feedback can change the result.

## Why the original comparison failed

Slurm recorded success for the MPI step and [failure for job 1896315](stderr.txt). All four mismatches occurred in zero-based column 29 of the inventory after cooling. The maximum fractional differences in gas mass, gas energy and tagged mass were 1.29 × 10⁻¹⁴, 9.03 × 10⁻¹⁴ and 1.87 × 10⁻¹³. The three components of momentum passed the original comparison. With 18 gas variables and three leading columns, column 29 corresponds to Fortran entry `nvar+9`. The [diagnostic](../../../patch/cuRamses/diag_eint.f90#L402-L418) increments that entry on a second visit to an already counted particle slot. The all-level traversal after cooling encountered 6,049 to 6,070 more such visits with 32 ranks. Both runs counted 51,043,042 distinct dark matter slots. The counts of repeat visits alone cannot establish whether a live particle occurred twice.

## Independent check of live particle lists

Job [1896924](../g451_l32_lists_1896924/diagnosis.json) read the existing logs and the restart header. The [test](../../tools/g451_l32_lists.py) verified the original restart overlap at step 572 and compared all 33 fields before and after the AGN call at each of the four steps. At this boundary the code follows the merged lists. Each comparison found 51,043,042 dark matter particles, zero repeat visits and zero invalid links. The largest relative difference in their total mass was 5.46 × 10⁻¹¹ or less.

The audit also checked the first five particle tree rebuilds in each run. Free lists, occupied slots and particle counts agreed within every rank. The two aggregate checksums of particle state agreed before and after each rebuild within each run. They exclude positions and cannot establish exact particle trajectories across runs. The [diagnostic](../g451_l32_lists_1896924/) preserves the failed Slurm result and makes no change to production. Larger MPI counts remain under [separate study](../g451_scale128_1896551/README.md).

Verify `artifacts.sha256` and `grammar.sha256` here and `grammar.sha256` in the diagnostic directory. The run manifests refer to the original files on Grammar.
