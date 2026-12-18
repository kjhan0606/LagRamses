# Minmod control for the long-only QUMOND experiment

Grammar 1777187 completed 619 steps. At the next update rank_12.log
reported one nonpositive raw gas energy after transport and synchronization.
Its minimum was −1.265e−14 in code units. The job stopped without a
snapshot. Jobs 1777193, 1778479 and 1778480 depended on its success
and did not run.

The isolated relink 1778496 used the [uniform retry](../peak_retry_build_1774790/)
with slope_type 1 as the guard and the restored value. It checks that
unew equals uold on the active level before transport. A nonpositive
thermal state triggers one synchronized retry on the entire periodic
grid using zero slopes. The solver rejects a failed retry. The diagnostic
is restricted to the unrefined CPU parent. It must not be applied at an
AMR boundary. See compact.sha256 for local checksums and artifacts.sha256
for the executable and build files on Grammar.

The [two-step exercise](../peak_long_retry_1778501/) forced a retry at
the first step and then used minmod. All 256³ accepted states had
positive internal energy at both steps. The maximum normalized transport
imbalance was below 6.8e−21. No snapshot was written. The exercise
cannot establish the behaviour at step 620. For the replay we require
the same first 619 steps within the stated tolerances and a first retry
at the original event. Any recovered solution includes a change of
transport order and must be identified in model comparisons.
