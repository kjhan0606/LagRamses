# What changes when we redistribute G451 across MPI ranks?

## Why the integrations started with 8 and 16 ranks

The [continuation script](../../tools/g451_resume.sbatch) kept the MPI counts used in the early gas tests. With eight ranks in ΛCDM and sixteen in QUMOND the reader could restore the Hilbert domains from each checkpoint. The [earlier failures](../g451_rank_changes_1896170/README.md) illustrate why a change in the Slurm task count alone can fail. The measured [memory use](../g451_resources_1891397/README.md) describes the initial runs. It does not determine which rank count minimizes the time to the next redshift.

## Restoring the gas before the first stars

On 30 December 2026 two jobs used [the migration code](../../tools/g451_migrate.py) at revision `1dbebd3f9`. They measured the gas and the tracer after redistribution. Both checkpoints have cells at levels 8 through 12 with a ceiling of 20.

| Model | Output | Redshift | MPI ranks | Relative gas mass difference | Relative tracer mass difference |
| --- | --- | ---: | ---: | ---: | ---: |
| [ΛCDM 1896633](../g451_migrate_1896633/migration.json) | 00003 | 58.832 | 8 → 32 | 2.22 × 10⁻¹⁶ | 4.44 × 10⁻¹⁶ |
| [QUMOND 1896632](../g451_migrate_1896632/migration.json) | 00004 | 48.982 | 16 → 64 | 4.44 × 10⁻¹⁶ | 0 |

ΛCDM reused the [previous copy](../g451_repack_1896246/layout.json). For QUMOND the job wrote a temporary copy of 10,865,660,992 bytes. It reversed the permutation and [checked 339 arrays](../g451_migrate_1896632/checks.txt). The [gas measurement](../g451_migrate_1896632/measured.json) recovered 48,559,365 leaves, peak hydrogen density 0.02399 cm⁻³ in the tagged gas, zero stars and zero sinks. The copies represent the same epochs as their respective inputs. Neither job advanced the simulation.

## A comparison at fixed rank count

At step 480 the original QUMOND partition gave the busiest rank 2.655 times the mean number of octs. A second partition reduced that ratio to 1.038. In the [two integrations](../g451_control_1895796/comparison.json), the same test executable advanced four steps on 16 MPI ranks. Both made 217 solver iterations. The reference took 1439.97 s and the new partition took 1024.13 s, a 28.9% reduction in elapsed time. Slurm used [nine nodes and three nodes respectively](slurm.psv). Node placement and partition both changed. This comparison cannot isolate the effect of the partition or measure scaling with rank count.

The [spatial comparison](../../tools/g451_balance.py) matched 51,407 samples across 13 field evaluations by coordinates, level and time. The largest relative rms differences in acceleration were 1.51 × 10⁻¹³ across the box and 1.82 × 10⁻¹³ in the traced region. Both relative rms density differences stayed below 1.24 × 10⁻¹⁶. These results apply to the sampled cells. The MPI step of 1892173 completed, but the job failed the [original momentum check](../g451_scale_check_1895780/diagnostics.json). Job 1895796 supplied the missing reference and left that failure in place.

## How much does the order of summation matter?

Grammar job 1896680 [summed the same gas cells](../../tools/g451_order.py) before and after the change of partition. It multiplied each momentum density by the cell volume and varied how it summed those contributions within each rank. The sequential and pairwise tests used the same linear sum of rank totals. The collective in the production MPI library can use a different tree.

| Snapshot | Ranks | Largest relative change in a component of momentum, sequential sum | Components outside the original tolerance |
| --- | --- | ---: | --- |
| [ΛCDM 00003](../g451_order_1896680/l3/order.json) | 8 → 32 | 1.64 × 10⁻⁹ | None |
| ΛCDM 00003 | 8 → 128 | 5.46 × 10⁻⁹ | None |
| [QUMOND 00003](../g451_order_1896680/q3/order.json) | 16 → 64 | 1.16 × 10⁻⁶ | y |
| QUMOND 00003 | 16 → 128 | 1.44 × 10⁻⁶ | y, z |
| [QUMOND 00004](../g451_order_1896680/q4/order.json) | 16 → 64 | 1.16 × 10⁻⁶ | x, y, z |

Pairwise sums passed the original comparison in all five cases. Python's `math.fsum` gave identical totals for each pair. In QUMOND output 00004 the sums of absolute contributions exceeded the absolute net components by factors of 3.66 × 10⁷ to 1.50 × 10⁸. The sequential difference in the vector norm divided by √(2 M E) was 1.32 × 10⁻¹⁴, where M is the gas mass and E is the integrated gas energy. Cancellation can therefore cause a failure even when every cell is unchanged. The frozen snapshots alone cannot explain the discrepancy during evolution.

## One update at redshift 48.982

The [queued comparison](queue.txt) uses revision `4529d621a`. Jobs [1896819](16/policy.txt) and [1896820](64/policy.txt) start at step 621 with the same production executable, physics, and [effective namelist](16/effective.nml). The original layout uses 16 ranks and the redistributed copy uses 64. The executable records its usual gas totals and independently accumulates each rank's totals with at least 30 decimal digits of precision. The [comparison](../../tools/g451_wide.py) sums these partial results with 64 decimal digits before conversion to double precision. It checks the saved time, field evaluations, residuals and the production overlap. The original tolerances remain in place. Both jobs suppress new dumps and backups.

Job 1896821 depends on both measurements succeeding. The [separate timing study](../g451_scale128_1896551/README.md) compares progress in ln a per hour and core hours over the same interval within each model. These tests leave the ongoing ΛCDM integration and the two redshift 39 continuations unchanged.

Check this directory with `sha256sum --strict -c artifacts.sha256` and each sibling job archive with `sha256sum --strict -c grammar.sha256`. The input and parent manifests refer to the files on Grammar.
