# Test the G451 QUMOND solver on the redshift 29 restart

The [earlier timing result](../g451_z39_remap_1921579/measured/) used a
different build. [Grammar job 1924418](registration.txt) depends on the
successful completion of production job 1913546. The test has reduced
priority and requests 64 CPUs and 384 GiB for up to 70 minutes.
1924417 in the scheduler response is a test-only estimate. We submitted
one job and checked the spooled script against the staged file.
The comparison and the next production integration do not depend on it.

[The script](../../tools/g451_q29_remap.sbatch) checks the saved writer,
the epoch, the checkpoint hashes, the full gas inventory and the MPI
layout. It skips the trial if it finds particles, stars, any previous
births or sinks. The production control uses the binary from 1913546.
The trial changes just the object that implements the potential
predictor. All other objects must match the 1897171 reader.

The [template](template.nml) uses the same particle and sink capacities
as the next planned production step. The start step comes from the
verified checkpoint. The stop is three steps later. Each method runs
twice in opposite order. The [checks](../../tools/g451_q29_remap.py)
cover sample addresses, errors at each epoch, the two physical clocks
and the actual use of the predictor. No snapshot or backup is allowed.
[Fourteen software tests](tests.log) passed in isolation. At submission
the physical replay was pending. A successful replay would still cover
only gas before the first stars.

The [policy](policy.txt) records the working directory and storage limit.
The [submission revision](revision.txt) pins all scripts and tests.
