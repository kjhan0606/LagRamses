# Group 480 matched epoch preparation

Grammar 1759572 at dc66ce19 verified the [L11 evolution census](../g480_evolve_1758757/README.md) against its archived log. The [test](../../tools/g480_series12.py) splits one L11 mass into eight equal L12 children in each synthetic census, placing four children on each of two tree levels. It checks unit mass and the finest particle occupancy fraction, and rejects missing, duplicated and corrupted census rows. It also checks the existing adaptive reader on its archived L11 log. These are software tests. No L12 simulation result is implied.

The [interpolation test](../../tools/g480_match.py) checks a linear acceleration history on nonuniform epochs, exact endpoints, rejection of extrapolation, and a known rescaling with a bulk shift. It passed separately in 1759545 and within this replay. Stepwise gravity comparisons retain the first order time interpolation uncertainty as a measured sensitivity by omitting one sample at a time. The pre-kick velocities are excluded.

## Submitted chain

The L11 run 1759522 uses the [time series build](../g480_build_1759506/README.md). Its analysis 1759546 requires the L11 evolution and interpolation test to succeed. The [L12 short run](../../tools/g480_series12.sbatch) 1759575 waits for 1759546, the initial L12 force validation 1759091 and the paired initial analyses 1759092 and 1759489. The L12 run uses the same binary as L11, a maximum fractional expansion step of 0.025 and 12 coarse steps. The reader used a different step cap, so compare the initial counts and first force before any drift. The [proposed namelist](proposed.nml) precedes the runtime audit. The effective file will be /gpfs/kjhan/RAR_QUMOND/runs/g480_series_1759575/effective.nml. No full dumps or backups are scheduled.

Job 1759576 requires successful completion of 1759575. It checks both force series at matched expansion factors using each epoch sequence as the reference in turn. Different short wavelength modes remain in the initial conditions. The test measures resolution sensitivity in a common region before galaxy formation. It cannot establish the final halo shape or the present-day rotation curve.
