# Group 434 QUMOND runtime to later epochs

The [24-step checkpoint](results/qumond_g434_adaptive_1764616)
reaches z = 94.521516 on 72,006,460 leaves with 16 MPI ranks.
The 15 steady steps following restart take a median 727.73 seconds
per step in the Grammar rank-zero log. The first restart interval
takes 1,613.07 seconds and is excluded from the steady cost.

For a spatially flat matter plus Lambda background with no
radiation term, the code time interval is the integral of
1/[a^(3/2) sqrt(Omega_m + Omega_Lambda a^3)] in a. The registered
background uses Omega_m = 0.0493017. Integrating between the two
verified checkpoints gives 1.359921 code time units, compared with
the measured 1.360000 in the integrator. The difference is small
for this runtime projection.

| Target z | Remaining code time | Steps at 0.085 | Days at the measured median |
| ---: | ---: | ---: | ---: |
| 49 | 24.341 | 287 | 2.42 |
| 19 | 47.742 | 562 | 4.73 |
| 9 | 59.496 | 700 | 5.90 |
| 3 | 69.525 | 818 | 6.89 |
| 1 | 73.406 | 864 | 7.28 |
| 0 | 74.806 | 881 | 7.42 |

The table models steady execution on the current mesh and at fixed
code timestep. It excludes queue and restart overhead, future
refinement, changing hydrodynamical and stellar constraints, and
increased gravity iteration counts. The table neither establishes
accuracy at late times nor forecasts a final completion date.

Grammar job 1765335 tests eight 0.170 steps against the existing
16 steps of 0.085 from the same step-eight QUMOND checkpoint at the
same final epoch. The run saves one new checkpoint and zero backups.
Job 1765341 compares corresponding native AMR leaf values at the
endpoint. It requires common leaf geometry and reports differences
in gas density contrast, velocity, specific internal energy, and
force inside and outside the original zoom mask. The earlier
[timestep test](results/qumond_g434_timestep_1764627) used two
fine steps at z near 98 and compared global diagnostics only.
