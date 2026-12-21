# Expected time to the next checkpoint in three running parent-box integrations

Grammar job 1804380 sampled the three jobs on 2026-12-21 at 23:38 KST. Each branch restarts from a completed checkpoint at a = 0.01169987779 (z = 84.47). The paths in forecast.json identify each restart source. The three runs belong to the 100 comoving Mpc/h experiments. The candidate galaxy zooms use a separate 25 comoving Mpc/h box and different initial fields and meshes.

| Job | Integration | Last completed update | Next output | Hours from last complete update, using last 4 / 12 steps | Hours left in allocation at sample |
| ---: | --- | ---: | --- | ---: | ---: |
| 1793735 | ΛCDM with galaxy formation physics | 301 | a = 0.01387312 (z = 71.08) | 4.48 / 4.50 | 31.14 |
| 1793734 | QUMOND with galaxy formation physics | 252 | step 320 at the paired epoch | 23.12 / 5.41 | 31.00 |
| 1796620 | Level-14 QUMOND control | 194 | step 240 | 14.67 / 14.48 | 35.74 |

We counted completed updates through the native cumulative timing line. Each forecast multiplies the number of remaining updates by the median difference between successive cumulative times. For ΛCDM we estimate the number of updates using the recent change in scale factor and the actual output scale factor. For QUMOND the output step is prescribed. The estimates exclude output, postprocessing, and any further change in speed. Each estimate starts at the last completed step. Some of the next update had already elapsed when Slurm was queried. The two windows give extrapolations and carry no statistical confidence level.

The QUMOND run 1793734 slows at step 249. At steps 245 to 248 the solver logs 37 to 41 summed iterations per coarse update and uses 282 to 305 seconds. Steps 250 to 252 each log 250 iterations and take 1233 to 1252 seconds. The total leaf count also starts to change at the transition. The observed coincidence does not identify the numerical cause. The four-step forecast samples the new regime. At the measured rate the allocation has about eight hours beyond the forecast for this branch. Until the next dump closes and the full job validates the output, the earlier checkpoint remains the recovery source.

The three CSVs preserve the completed step records. The JSON stores exact byte counts and hashes for the parsed log prefixes. Job 1804373 stopped on the first ΛCDM restart record, where the native code prints only a fine-step identifier. Job 1804380 also checked the fine-step identifier against the independently logged inventory and completed all three histories.
