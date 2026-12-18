# Read-only inspection of a timed-out dwarf parent

Grammar job 1779175 is a fixture check on the actual 1756863 timeout
and its previously verified 32-rank checkpoint. The test reads the
snapshot and compares the complete particle inventory and digest with
job 1774122. Grammar job 1779176 waits for both a successful fixture
and termination of the live 24-rank parent 1774170.

If 1774170 completes with its verified redshift-zero marker, 1779176
records that no timeout check is needed. If the parent times out, the
job accepts only a new non-symlink checkpoint with a COMPLETE marker,
matching HDF5 and metadata files, a later epoch than the input, correct
output counters, exactly 512^3 distinct particle IDs, the expected
particle masses, finite coordinates and velocities, and the specified
cosmology. The job records SHA-256 digests and rejects unexpected
fatal or convergence errors in the parent log. A cancelled or otherwise
failed parent is not treated as a recoverable timeout. Failure of the
fixture prevents the production inspection.

Both jobs request one CPU, 8 GiB and at most 45 minutes. The inspection
reads the existing data and produces a small JSON receipt. It writes no
snapshot or backup and neither cancels nor starts a simulation. A valid
checkpoint inventory does not validate a restart or complete the parent.
A separate one-step restart and gravity check, a continuation, and
reconnection of the target-selection jobs remain necessary after a
verified timeout checkpoint. The job's source revision is
`94f62c11f46b233107b066749a0a19e5f1be3c1d`. Submission is not evidence
of completion.

The fixture subsequently completed in 1 minute 19 seconds with exit
code 0. It reproduced the earlier checkpoint receipt, including
134,217,728 distinct particle IDs and the exact SHA-256 digest of the
25,020,988,168-byte data file. `fixture_inspection.json` records the
measured epoch and counters. The production inspection remains pending
on 1774170. The fixture validates the inspection path against one known
checkpoint. It does not validate a future checkpoint or a restart.
