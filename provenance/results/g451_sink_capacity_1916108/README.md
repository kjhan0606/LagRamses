# G451 black hole capacity at restart

The first G451 inputs provide eight sink slots for black holes.
The runtime stops when the sink capacity is exceeded. The
continuation now uses at least 2,000 slots in each L13 branch.
An already larger allocation is carried forward. The planner
adds a conservative 8 KiB per added slot to the memory budget,
about 15.6 MiB per rank for the change from eight to 2,000 slots.
The seeding rule, accretion model and AGN feedback settings
come from the verified parent namelist.

Grammar job 1916108 ran the production QUMOND cooling executable
on four ranks. Both arms restored the same step-four checkpoint
with two accreting black holes and reached step eight. The only
namelist change between the two restarts was the sink capacity.
The 250 numerical datasets agreed exactly, including the gas,
gravity, stellar and black hole fields. The 152 AGN depositions
and 16,872 accretion records agreed across all ranks. The code
reported a deposited energy of \(8.939208552217864\times10^{-11}\)
in code units in each arm. [Verified state and events](result.json).

All three MPI steps completed. The batch ended with code 1
because its first postprocessor looked for AGN events on rank
zero. The corrected verifier checked the saved states and all
four rank logs before the test snapshots were removed.
The original outputs are identified by their digests.
[MPI accounting](mpi-steps.psv) and [snapshot digests](snapshots.sha256).

This test measures the numerical effect of enlarging the sink
workspace on the small QUMOND fixture. The G451 production
trajectories will determine the number of black holes and their
feedback in the zoom region. [Regression tests](production-tests.txt).
