# Failure of the tracer transport calculation in the QUMOND parent

Two calculations stopped on task 11 in step 1431 at a scale factor of
0.09510. The [old logs](../peak_z9_r24_fault_1894369/) do not identify
the rejected quantity. Without the final tracer measurement we cannot
use this run to decide how much of the gas at z = 9 came from the
initial sphere of radius 24 cells. This test concerns the uniform parent.
G451 uses a separate zoom calculation.

## Reproduction

Grammar accepted [job 1920511](submission.txt) on 1 January 2027.
The [script](../../tools/peak_r24_diagnosis.sbatch) matched the copy
stored by Slurm at submission. The job runs only if 1894369 fails and
both G451 first outputs (1915476 and 1915477) succeed. We left the
three jobs and their dependencies unchanged. The [scheduler estimate](scheduler.txt)
came from a dry run. Job 1920510 in that file is a trial identifier.

Revision `ad64d2c415bef5fa93a13f46ba81ec2ebac2ec11` uses the
[verified executable](../peak_face_guard_1918940/). The diagnostic
build prints the two states and the numerical flux if the update
fails, then terminates all MPI ranks. It preserves the numerical
flux, timestep, thermal and density checks, and passive species.
The run reuses the initial conditions and stellar yield tables.
The [two-step test](pilot/effective.nml) checks the inventory at eight
stages against the original short calculation and examines the thermal
state on all 16 ranks. Only then does the [longer run](replay/effective.nml)
restart from the same initial conditions and attempt 1432 steps.
The [storage plan](policy.txt) excludes snapshots and backups.
The original parent excludes sinks and AGN. The production zoom has
its own physics configuration.

## Interpretation

The [analysis](../../tools/peak_r24_diagnosis.py) requires a nonzero
launcher exit and a matching rejection on rank 11 in step 1431 to
report a reproduction. It tests the density floor, internal energy
and sign of each passive density, including tracer slot 18. It uses
90 decimal digits to evaluate the recorded states and repeat the
update with both the recorded flux and a recomputed flux. Differences
in the sign of a small residual can indicate sensitivity to rounding.
The recorded inputs have already been rounded to binary64.

A successful batch exit with `R24_DIAGNOSIS_ONLY` means that
`diagnosis.json` reports either a reproduced failure or a completed
replay without the failure. Neither outcome supplies a z = 9 measurement.
The [unit tests](tests.txt) use constructed data and the MPI rejection
fixture. They do not identify the failed condition in the parent.
