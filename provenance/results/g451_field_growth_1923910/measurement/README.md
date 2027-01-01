# Acceleration differences across the gas tagged in Group 451

The magnitude of the outward peculiar acceleration can decline near
a moving density peak while accelerations across the gas become more
varied. We measured the latter from the stored three-dimensional fields
in two matched pairs of snapshots. The measurement needs neither a peak
nor an axis. In each model we subtracted the mean acceleration of all
tagged gas, including partially mixed cells, and weighted squared
deviations by tracer mass. A uniform acceleration cancels from the
result. The statistic has no radial sign.

| Quantity in 10⁻¹² m s⁻² | Model | z = 48.98211 | z = 39 | Fractional change |
| --- | --- | ---: | ---: | ---: |
| rms about the mean, tagged gas | ΛCDM | 9.5043 | 7.5935 | −20.11% |
| rms about the mean, tagged gas | QUMOND | 0.90256 | 1.1355 | +25.81% |
| rms over the box, volume weights | ΛCDM | 29.863 | 23.903 | −19.96% |
| rms over the box, volume weights | QUMOND | 10.220 | 13.109 | +28.27% |

The ratio of the rms deviations in QUMOND and ΛCDM rose from
0.0950 to 0.1495. The QUMOND value remained smaller. The
[change near the peak](../../g451_peak_axes_1923682/) is sensitive
to the choice of centre and plane. Neither statistic measures
rotational support. The gas distributions, initial perturbations
and expansion histories differ between models. The ΛCDM writer
precedes the next Poisson solve. A [separate restart](../../g451_force_clock_pair_1900233/)
showed a change in local accelerations on refresh at an earlier epoch.
The table compares the fields as saved. The sensitivity of the two
ΛCDM dispersions to a new solve remains unmeasured.

## Growth of the QUMOND field through the restart

The proper acceleration unit scales as a⁻³. From step 621 to step
779 the volume rms grew by a factor of 2.503 in code units and 1.283
in physical units. Across the next 113 steps, ending at redshift
32.53883, the physical rms grew by another 17.42%. Only QUMOND
contributes to the latter interval. The saved rms at redshift 39
agrees with both adjoining log estimates to within 6 parts in 10¹⁵.

| Steps | Updates | Sum of absolute log changes on regridding | Largest solver residual |
| --- | ---: | ---: | ---: |
| [621 to 779](steps_621_779.csv) | 158 | 7.15e-9 | 9.74e-10 |
| [779 to 892](steps_779_892.csv) | 113 | 5.17e-9 | 8.31e-10 |

The sums compare the volume rms immediately before and after replacing
the mesh at fixed time. They constrain jumps in one scalar. Local
acceleration errors can cancel and subsequent evolution can depend
on the refinement history. No comparison to an evolution on a fixed
mesh was made.

## Verification

Grammar job 1923910 completed in 46 seconds with two CPUs and passed
[five tests](tests.txt). The job read four snapshots and two log
prefixes. It produced no new snapshots or backups. The
[measurement plan](../README.md) documents the inputs and units.
The [report](report.json) includes the byte counts and digests of
the log prefixes, along with the stored moments and step summaries.
The original input paths are in [parents.sha256](parents.sha256).

Run `python3 -I -B check_report.py` to verify the archived hashes,
identities for the vector moments, ratios, times and individual log
increments. The check needs only the Python standard library.
