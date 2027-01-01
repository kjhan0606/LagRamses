# Placement for the G451 redshift-71 controllers

We added the Grammar partitions normal1 and normal2 to the live
redshift-71 planner 1917849 and resolution registrar 1917850 on
1 January 2027. The scheduler accepted each submitted configuration
in test mode before the update. Each controller kept its job number,
CPU and memory request, time limit, priority, script, and dependency.

Planner 1917849 waits for both L13 writers, jobs 1915476 and
1915477. Registrar 1917850 waits for the L12 planner 1915742
and the L13 planner 1917849. We verified the resource and dependency
records of both L13 writers after the update. The two writers were
still pending on priority. The added partitions give the controllers
more placement options once the dependencies finish.

The default partitions in the restart and resolution scripts now
match the eligible partitions of the live controllers. Submissions
from the recorded revision inherit the additional partitions.
Existing Slurm scripts use the revision recorded at submission.

[Before](before.json), [after](after.json), and [native checks](preflight.json).
