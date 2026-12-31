# Paired G451 restarts before redshift four

The G451 planner can divide early evolution intervals across
multiple Grammar allocations. It first tests whether both branches
can reach the planned science output. For the earlier outputs, it
also tries the established common midpoint when both legs fit.
If the direct interval and the preferred split exceed the budget,
the planner can select a shorter shared interval. It uses the new
timing measurements to plan the next leg. The limits are 46 hours
and 1,024 coarse updates per allocation, with the existing time
and step margins. Each branch writes one HDF5 snapshot per leg
and no backups.

Both branches use the same scale factor for every intermediate
output. The redshift-49 sequence can use the archived redshift-59
reference when the two legs fit. The switch to LLF with the
sonic-minmod slope limiter applies to any split interval toward
redshift 39. Paired rotation and galaxy figure analysis are
scheduled at the science outputs. The intermediate outputs
provide restart checkpoints.

Thirty-five regression tests passed. The scheduler fixture checks
two successive paired restarts before the common redshift-49
output and verifies the arguments and dependencies for the
redshift-39 planner and redshift-49 analysis. It uses fixture
checkpoints and does not measure a new galaxy. The native Slurm
preflight accepted the deployment. [Scheduler fixture](scheduler_fixture.json)
and [native preflight](preflight.txt).

Grammar planner 1915871 now waits for the ΛCDM and QUMOND jobs
1915476 and 1915477. It replaces pending planner 1915782 and
pins the revision recorded here. The accounting snapshot records
the two main runs, matched L12 controls, and first-epoch analysis
jobs as pending at registration. [Revision](revision.txt),
[deployment](deployment.jsonl), and [accounting](accounting.psv).
