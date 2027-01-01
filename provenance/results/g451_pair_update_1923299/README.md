# G451 at redshift 39

The two original zooms now have verified snapshots at a = 0.025.
Grammar job 1923299 compared the [LLF Lambda CDM repeat](../g451_llf_z39_1913267/)
with the QUMOND result of 1910324. The [previous pair](../g451_pair_update_1890162/)
defines the preceding epoch. All four steps of the pair analysis succeeded.

| Quantity | ΛCDM | QUMOND |
| --- | ---: | ---: |
| Coarse step | 1,020 | 779 |
| Proper Myr since redshift 99 | 50.91 | 128.69 |
| Stars ever formed | 0 | 0 |
| Sinks | 0 | 0 |
| Peak hydrogen number density in tagged gas in cm⁻³ | 0.03867 | 0.01224 |
| Finest level in tagged gas | 13 | 12 |
| Gas mass change since redshift 99 | +3.092% | −1.030% |
| Gas mass change since redshift 48.98 | +1.011% | −0.609% |
| Parent cells gaining mass since redshift 48.98 | 1,077 of 2,015 | 0 of 2,015 |
| Mean azimuthal velocity at 8 proper kpc in km/s | +0.366 | −0.00212 |
| Mean proper radial velocity at 8 proper kpc in km/s | +65.21 | +30.59 |
| Azimuthal dispersion at 8 proper kpc in km/s | 3.687 | 0.126 |

The gas masses refer to the fixed comoving volume selected by the
collisionless parent. Both outer rings use the peak in gas with a
majority of the G451 tracer. The signs of the azimuthal velocities
refer to separate axes. Neither sign indicates a rotating disc.
At all 36 samples, the absolute mean azimuthal velocity lies below
both the proper radial RMS and the azimuthal dispersion. Some inner
samples also fail the spatial resolution cut. No resolved interval
shows rotation above both measures. The [profiles](rotation/rotation.json)
add Hubble expansion to peculiar radial velocities before computing
the mean and second moment. No stellar frame or galaxy RAR exists yet.

## Continuation

The [controller](forward/plan.json) submitted ΛCDM job 1923828 and
reused QUMOND job 1913546 for redshift 29. Job 1923829 requires both
writers to succeed. The [launch record](forward/children.jsonl) binds
the two inputs and the paired analysis. The forecast of 6.58 to 6.60
hours for ΛCDM uses the last four and twelve complete updates, excluding
queue time. The effective inputs each request one new dump at a = 1/30
and no backups. Together the two dumps require an estimated 25.96 GiB
out of 63.21 TiB available at planning time.

Run `python3 -IsB verify.py` with Python 3.10 or later for the
[recalculation](verified.txt). Check artifacts.sha256 here and in
the rotation and forward directories. The full inputs remain under
`/gpfs/kjhan/RAR_QUMOND/analysis` with suffix 1923299.

The separate [stellar census](../g451_stellar_watch_1923742/) verifies
the particle counts and stellar birth conditions. The densities quoted
above use the evolved hydrogen field in the writer summaries. The star
formation test uses a fixed hydrogen abundance. The original mass table
in sample.csv.gz and both frames of radial velocity in the ring profiles
allow the checks in verify.py without reading either large snapshot.
