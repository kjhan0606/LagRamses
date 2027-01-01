# G451 continuation to redshift 71 within the Slurm wall limit

Grammar job 1916335 plans the next L13 interval after the first
verified outputs from jobs 1915476 and 1915477. It first checks the
forecast calibrated against the L12 integrations. If that forecast
exceeds the wall-time or coarse-step budget, it re-estimates the
interval from the measured L13 updates. When the full interval still
exceeds the budget, both runs stop at the same earlier scale factor.
Each interval saves one native HDF5 snapshot per model and zero
backups. The next planner uses the measured updates to choose a new
endpoint. It can repeat this process until both runs reach redshift
71.08182.

Grammar job 1916337 waits for the L12 plan 1915742 and the L13
plan 1916335. The registrar follows any intermediate planners and
launches the resolution comparison on the two verified outputs
at the final redshift. The analysis checks the snapshot number,
the sequence of parent checkpoints, the original initial conditions
and the executable lineage. The first QUMOND restart may use the
previously validated cooling relink. Later restarts use the same
executable as that restart.

Sixteen regression tests passed. The [scheduler fixture](registrar-fixture.jsonl)
exercised two intermediate planners before registering a comparison.
It checked both a pending successor and one that had already succeeded.
The two real registrations passed the Slurm preflight with their
actual dependencies. See the [new job IDs](jobs.psv), [accounting records](accounting.psv)
and [registration checks](registrations.after). The workflow awaits
the first L13 snapshots.
