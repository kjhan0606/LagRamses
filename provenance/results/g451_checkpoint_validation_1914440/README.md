# G451 checkpoint validation before the paired continuation

The stellar-birth analysis now calls the native 32-rank ΛCDM
restart verifier at redshift 39 and the fixed-rank verifier for
both models at redshift 4. The
[completed software suites](../g451_z4_replay_20270101/)
verified both changes using the same production code. The tested
revision differs from the deployed revision only in the fixed-rank
test's coverage assertion.

Grammar job 1914440 now waits for the original ΛCDM calculation
1913267. It reads the verified QUMOND redshift-39 output from
1910324 and reuses the queued QUMOND continuation 1913546.
The earlier replay 1914389 and controller 1914413 were superseded.
We cancelled replay 1914439 after verifying the completed suites.
Controller 1913619 remains held during the transition.
The [dependency check](verified_switch.txt) records the exact
revisions and current Slurm prerequisites.

The suites did not integrate the hydrodynamics. The continuation
requires the common redshift-39 analysis and subsequent validation
of each paired checkpoint. The redshift-4 interval is conditional
on the stellar rotation and particle count at redshift 7 and
the measured resource forecast.
