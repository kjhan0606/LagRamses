# RAR measurements for the later G451 outputs

Grammar test 1910234 completed in four seconds with exit code 0.
The test regenerated the real QUMOND restart deck for checkpoint
4. Tests for the \(z=29\) and later job arguments used example
snapshot headers and recorded Slurm memory from the earlier
rank tests. The example job IDs in test.json are fixtures.

The G451 continuation submits an RAR measurement after each
matched output at redshifts 29, 24, and 19. Each measurement
waits for the numerical checks on both models. It uses the
same stellar-frame, streaming, gravity, and pressure
measurements as the redshift 39 analysis. The job arguments
bind the measurement to the source revision and the
paired report for the matching epoch.

The next hydro interval depends on the paired checks.
A failure to submit the RAR job goes into the submission
record and the validated hydro submission can still proceed.
The fixture exercises both the successful scheduling of a
measurement and a Slurm rejection of a measurement at the
last epoch.

Grammar job 1910241 replaced pending controller 1910083.
It waits for the redshift 39 mass and kinematics checks
1910074 and 1910075 and carries the tested revision. Both
ongoing hydro jobs and the separate redshift 39 RAR
measurement 1910207 continue under their existing
dependencies. The test launched no integrations. The
additional measurements write compact tables and use the
snapshots already scheduled for the zoom pair.
