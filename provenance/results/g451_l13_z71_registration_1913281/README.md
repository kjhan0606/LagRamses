# G451 L13 continuation to redshift 71.08182

Grammar job 1913281 waits for the controller of the first L13 pair
(1912304). It reads that controller's recorded ΛCDM and QUMOND job IDs
and submits a planner that runs after both outputs pass validation at
redshift 84.47098. The high-resolution runs keep their original 32 and
64 MPI ranks, respectively, and restore the saved Hilbert ownership.

The planner estimates the work from the completed L13 integrations
and the measured ratio of the tracked L12 intervals. It records the
memory measurements, planned wall times and available space before
submitting either branch. Each branch requests one checkpoint at the
same scale factor, 0.01387312356273937, and zero backups. The restart
checks the particle inventory, stellar and sink state, thermal
positivity, and the overlap with the saved parent.

Four unit tests passed. Replay with the original ΛCDM and QUMOND
namelists checked the reconstructed L13 decks and verified that both
keep HLLC and the same slope setting. Separate tests used synthetic
checkpoint headers and scheduler replies to exercise the registration
and submission branches. The actual L13 checkpoints and their measured
resource requirements will be available when the pending Slurm
dependencies finish.

The [Slurm record](slurm.psv) includes the source revision and the
checksum of the registered script.
