# G451 resolution comparison through redshift 49

The two initial resolutions use views of the same G451 initial
hierarchy. The comparison samples the gas density and the G451
tracer in 2,015 registered base cells. Within each cosmology it
samples the centre-relative force on six spheres at the same
positions in both resolutions. The tracer statistic uses the
tracer-weighted gas mass divided by total gas mass in each region.
The report gives the QUMOND minus ΛCDM difference at each resolution
and the change in that difference from L12 to L13.

Grammar completed read-only replays [1916758 at redshift 71.0818](z71-replay.json)
and [1916760 at redshift 48.9821](z49-replay.json) in 31 and 29 seconds.
Each replay read the same original snapshot at both inputs for each
cosmology. The measured density and force-vector differences were
zero. There were no active stars in those historical snapshots.
The tests validate the reader through both epochs. The distinct
L12 and L13 comparisons require the four new checkpoints.

On 1 January 2027 we replaced the pending redshift-71 registrar
1916462 with [1916829](z71-after.job), keeping its dependencies on
1915742 and 1916460. This fixes a branch that selected a restart
path during replay and left the science checkpoint paths unset.
The [redshift-49 registrar 1916830](z49-after.job) waits on 1916557
and 1916460. It follows the verified planner receipts through any
intermediate outputs and submits the comparison after the four
writers finish. It records a resource review if either plan needs
one. Each analysis reads the existing HDF5 outputs and writes
small comparison reports.

Thirty-one regression tests passed. A [scheduler fixture](scheduler-fixture.json)
also verified the submission after an intermediate planner and
the dependency on the science writers that were still active.
Slurm confirmed that the initial L13 simulations, 1915476 and
1915477, were still waiting for priority at deployment.
