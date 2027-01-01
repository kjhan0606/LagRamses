# G451 wall time during refinement between redshifts 71 and 49

The [original planner](../g451_sink_population_1919917/) uses recent
step times and a factor of 1.5 for the wall limit. The [L12 timing
record](../g451_budget_1890312/) showed that 160 QUMOND updates from
redshift 71 to 59 took about twice as long as forecast. Here we use
the timing of mesh changes to test the risk to L13. All times exclude
the queue.

## Measurements

The [replay](replay.py) matches the rank-zero log digests to the original
manifests, checks the step indices and stops at the stored scale factor.
The table reports [actual MPI times](original.json) for L12 QUMOND.
Medians omit the first update of each restart. Change counts include it.

| Last redshift | Grammar | Updates | Mesh changes | Median seconds without a change | Median seconds with a change |
| --- | --- | ---: | ---: | ---: | ---: |
| 71.08 | 1802555 | 160 | 0 | 170.97 | — |
| 58.83 | 1804769 | 160 | 98 | 176.66 | 440.02 |
| 48.98 | 1804835 | 141 | 141 | — | 438.96 |

The association does not isolate a causal cost. The grid hierarchy,
rank placement and load can change. The [earlier replay](../g451_regrid_1860437/)
also showed that changing the initial Poisson guesses can alter the cost.

## Scheduling test

We scaled each model's L12 times by the ratio of the estimated L13
MPI time to the measured L12 time for the interval ending at redshift 71.
The [first-step estimates](../g451_z71_rehearsal_1919917/) give factors
of 1.663 for ΛCDM and 3.095 for QUMOND. Neither factor is a measurement
of the full L13 interval. The original plan asks for 31 and 36 hours
to reach redshift 59. The scaled times are 20.63 and 47.00 hours.
The second job could lose all its work before writing a checkpoint.

For L13 QUMOND on the way to redshift 49 we test the cost of changing
the mesh on every update. Let R = 438.96 / 170.97 and f be the fraction
of steps with a mesh change. Each recent time per unit of simulation
clock is multiplied by R / (1 + (R − 1) f). This assumes a linear mixture
of the two costs. The last four and twelve updates exclude the possibly
shortened final update. The planner takes the larger of these estimates
and the existing forecasts. If both windows already consist entirely
of changes, the adjustment is zero. The timing rule does not change
the integrator, solve tolerance, feedback or time step.

The [revised replay](revised.json) covers the archived steps in order,
charges a full step for each fractional endpoint and allows startup
and end overheads per restart. It can repeat an update at a split.
The markers used by the timing reader are tiny fixtures. The test
assumes ample disk space, pilot memory and zero new particles.

| Output redshift | ΛCDM hours / request | QUMOND hours / request |
| --- | ---: | ---: |
| 64.70 | 10.21 / 16 | 17.72 / 46 |
| 58.95 | 10.41 / 16 | 30.09 / 46 |
| 53.36 | 10.81 / 17 | 30.53 / 46 |
| 48.98 | 9.36 / 15 | 25.49 / 38 |

These are conditional output times. Each leg in this example uses one
common scale factor, one snapshot per model and no backups. The four
pairs total about 563 GiB. GPFS had 71,658,240,999,424 bytes free at
the check. Actual timings and storage checks at each restart determine
the number of outputs. The [87 tests](suite.txt) cover the planner,
repeat restarts, registration, matching and analysis. This test does
not run the simulation or validate its physical results.

On Grammar use the following commands here at the recorded revision.
They require the original six rank logs and the compact reference files.

```sh
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1
/home/kjhan/miniconda3/bin/python -IsB replay.py | cmp - original.json
/home/kjhan/miniconda3/bin/python -IsB replay.py revised | cmp - revised.json
```
