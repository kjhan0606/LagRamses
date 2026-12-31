# Matched G451 resolution comparison at redshift 71

The next resolution comparison uses the L12 and L13 continuations
at the shared scale factor 0.01387312356273937. It measures how
starting with one more grid level changes the gas and tracer mass
in the 2,015 registered base cells. Both runs can refine during
evolution. Within each cosmology the two snapshots are sampled at
the same positions on six spheres around the L13 hydrogen density
peak in the progenitor intersection. The shell measurements use
accelerations relative to that centre and record the native cell
coverage at both resolutions.

Grammar job 1916040 waits for the two existing continuation planners
1915742 and 1915958. It reads their child job IDs and registers the
comparison when their four outputs are available. The comparator
checks the second native output, the checkpoint ancestry, and the
corresponding effective transport and executable records. The L13
QUMOND run can use the pinned cooling relink whose separate replay
matched all 250 numerical datasets. This comparison produces analysis
tables from the planned snapshots. [Deployment accounting](accounting.psv)
and [dependency record](register.job).

Grammar job 1916041 completed a read-only verification in 30 seconds.
It used the older native L12 snapshots from 1802556 and 1802555.
Repeating each file on the two sides returned zero density difference
in the 2,015 registered cells and zero force-vector difference on all
six spheres in both cosmologies. Each historical checkpoint contained
zero active stars. This verifies the reader and measurements at the
target redshift. The comparison of distinct resolutions awaits the
new outputs. [Replay report](replay.json) and [verification](replay-verification.json).

Thirty-five regression tests passed. The scheduler fixture verified
that the comparison waits for jobs still active when the registrar
runs and records a wait if a planner pauses for resource review.
It also checked the published QUMOND release against the original
initialization binary and the saved cooling proof.
[Regression tests](tests.txt) and [fixture](registrar-fixture.json).
