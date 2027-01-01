# G451 L13 particle allocation on Grammar

Grammar planner 1916397 waits for the first L13 ΛCDM and QUMOND
outputs from jobs 1915476 and 1915477. The QUMOND continuation
allocates at least 1,048,576 particle slots per rank. At subsequent
restarts the planner uses the busiest rank in the checkpoint to
check whether the allocation needs to increase. The planner charges
the extra arrays to the current memory budget.

The [four-rank native test](../g451_particle_capacity_1916363/)
compared 65,536 and 1,048,576 fixed slots per rank using the G451
QUMOND cooling executable. The gas, gravity, stellar and sink
datasets agreed exactly, along with the AGN and accretion records.

Grammar job 1916399 waits for planner 1916397 and the L12 planner
1915742. It registers the resolution comparison at redshift 71.08.
The stage can follow the intermediate L13 planners if the matched
continuation needs more than one allocation. Both replacements
passed native Slurm preflight and were verified after release.
[Job graph](jobs.psv), [Slurm accounting](accounting.psv) and
[registration checks](registrations.after).
