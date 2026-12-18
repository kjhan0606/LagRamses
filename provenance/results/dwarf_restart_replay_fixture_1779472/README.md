# Timeout restart comparison fixture and conditional replay

Grammar 1779472 completed with exit code 0. It used the logged
original 1756863 trajectory and the previously performed restart gate
1774122. The parser reproduced their step-1375 mass, potential energy,
kinetic energy and expansion-factor comparison. No simulation was run
and no new snapshot was made in the fixture. The agreement is limited
to the printed diagnostics and one interval.

Grammar 1779473 waits for both this fixture and the read-only timeout
inspection 1779176. If the current parent 1774170 completes at redshift
zero, the replay records that it is not needed. If the parent instead
times out and 1779176 validates a new checkpoint, 1779473 reads that
checkpoint, checks its digest and original inputs, and runs one DMO
coarse interval. The job compares the restored diagnostics with the
same interval already recorded after the checkpoint by the parent. A
missing reference step, nonconvergence, a nonfinite state, an unexpected
output or a mismatch rejects the replay. The replay does not itself
continue the parent to redshift zero.

The conditional replay requests 24 CPU tasks and 16 GiB per CPU for at
most 90 minutes. It specifies neither node count nor exclusivity and
uses `shm:ofi` for MPI. The effective namelist is generated in the new
job directory after a real checkpoint passes inspection. Its dummy output
is `noutput=1`, `aout=1.1`, `tout=1e100` with `foutput=fbackup=1e9`.
No snapshot or backup is planned. The one-step check is not proof of
particle-by-particle identity, long-term stability or force convergence.
