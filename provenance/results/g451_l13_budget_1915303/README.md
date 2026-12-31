# G451 paired restarts near the wall-time limit

At the provisional ΛCDM rate in the
[redshift-49 planning record](../g451_l13_intermediate_1915060/README.md),
the intervals from redshift 49 to 39 and from 39 to 29 take about
24.3 and 31.4 hours, respectively. These estimates extrapolate 39.91
hours from the archived scale factor at redshift 71 to the one near
redshift 49, in proportion to the change in log(a). The 50 percent
allowance gives requests of 37 and 48 hours. The latter exceeds the
46-hour ceiling for the G451 job plan. These figures use the ΛCDM
first-step timing with the archived evolution rates. The allocation
requests will use the measured rate of each L13 branch.

The planner compares the mean rate of the last completed interval
with the rates over four and twelve full coarse updates. The
forecasts charge the measured startup and output overhead once.
They use logarithmic expansion for ΛCDM and supercomoving time for
QUMOND. A direct evolution interval is preferred. If time or coarse
steps alone prevent it, the planner tests both halves at a common
intermediate scale factor. For the interval from redshift 39 to 29
that factor corresponds to redshift 33.641. Filesystem space must
cover both planned pairs and their margin before the intermediate
jobs are submitted. Each branch writes one checkpoint per job and
no backups. The final interval is resized from the measured
intermediate runs. The existing paired analysis runs at the science
epochs. The midpoint uses the transport settings of its interval.

The timing parser was checked against archived L12 ΛCDM job 1802556
and QUMOND job 1910324. Fourteen unit tests passed. A simulated
scheduler exercised the route with a direct late interval and the
route with both an early and a late split. It checked the job
dependencies, the native output numbers and the rotation decision at
the science epoch. This verifies the code and registration. No L13
simulation output had been produced for the pair.

Grammar registrar 1915303 replaces pending registrar 1915234 and
pins `29b060d4d4b5332c11323c319cc086798976a283`. Both use stage
1914681 and depend on controller 1914870. At 05:54:48 KST on
1 January 2027, QUMOND first-step job 1914869 was pending for
priority. Slurm then estimated a start of 08:02 KST on 2 January.
The two notification jobs and the other analysis dependencies kept
their original submissions.
