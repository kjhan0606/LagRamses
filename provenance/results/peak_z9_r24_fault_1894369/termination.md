# Final state of the radius-24 tracer run

At 23:10:22 KST on 1 January 2027, Grammar terminated job 1894369
at its time limit. Task 11 had reported a failed low-order update at
step 1431. The [earlier records](reproduction.txt) place the failure at
a scale factor of 0.09510 in both attempts. The old executable does not
identify which condition failed. The run did not deliver the requested
measurement of the origin of gas at redshift nine.

The [scheduler record](termination.txt) shows that Slurm cancelled
1894370 after the failed prerequisite. That job required the final
tracer data. Releasing it from its dependency would not supply the
missing measurement. The failure condition for the [diagnostic
replay](../peak_r24_replay_1920511/) is now satisfied. Only successful
completion of the G451 zooms 1915476 and 1915477 remains as a scheduling
condition for 1920511. The replay stops after at most 1432 steps. It
cannot replace a successful tracer integration. The G451 zooms and
their first report 1915482 are independent of these tracer results.
