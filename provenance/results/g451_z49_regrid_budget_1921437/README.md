# G451 restart planning on Grammar, 2 January 2027

Job 1921437 waits for both first high-resolution snapshots. It
replaces 1919917 and uses [revision dd6c0cf80](revision.txt).
The [timing replay](../g451_z49_rehearsal_1919917/) found that the
earlier estimate could run out of wall time if the QUMOND cost per
step increased as it did on the lower-resolution mesh. The planner
uses measured wall times and mesh changes to schedule both models
on a common clock from redshift 71 to 49. Each restart allows one
scheduled snapshot per model and zero backups. No production
calculation was cancelled or restarted in this update.

The [eight pending jobs](registration.psv) passed the [scheduler
checks](preflight.json). We submitted them on hold, checked
the stored scripts, resource requests and dependencies, then
switched to the new jobs. The [Slurm records](accounting.psv)
confirm that all eight old submissions were cancelled with
zero elapsed time. The new arguments contain the replacement
job IDs. The seven analysis and registration scripts keep their
original source revisions. The [15 other jobs](protected.psv)
kept their commands, directories, resources and dependencies.
Jobs 1915476 and 1915477 were both awaiting allocation.

The controller revision also includes the previously committed
checks for black hole capture records. The [14 tests](sinks.txt)
cover capture accounting and capacity. These checks do not change
the simulation binaries. The controller and the [replay](../g451_z49_rehearsal_1919917/revised.json)
used the same restart module digest. The revised schedule still
needs validation against the L13 runtime and the native snapshots.

Grammar keeps the transaction and verification scripts in
`/gpfs/kjhan/RAR_QUMOND/analysis/g451_mesh_wall_JP8eo1NT`.
