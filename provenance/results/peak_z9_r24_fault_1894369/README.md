# Repeated face rejection in the wider QUMOND tracer run

Jobs 1801210 and 1894369 use the same parent executable, initial gas, and
radius-24 tracer. Both reach coarse step 1431 with a scale factor of
approximately 0.09510. Slurm task 11 in both runs reports a failed
low-order direction. The [face-loop records](face-loop.psv) count tasks
reporting completion of the local face loop at that step. Job 1801210 reached the wall-clock limit.
Job 1894369 remains allocated at the time recorded in the
[reproduction log](reproduction.txt).

The face kernel tests density, thermal energy, and nonnegative passive
densities in two updates computed from the low-order flux. The earlier
binary reports only the failed check and exits the affected rank. Other
ranks can wait in subsequent communication. The earlier log gives
neither candidate state and leaves the specific failed condition
undetermined.

Revision 2dc6a730a prints the inputs, candidate states, and CFL on
rejection, then aborts the MPI communicator. The scalar unit test
reproduces the earlier admissible flux exactly and observes the
rejection of a constructed update below the density floor.
[Grammar job 1918940](../peak_face_guard_1918940/) verified the relink
against the original parent. A deliberate rejection on one rank
terminated both ranks. The observed fault is in
the radius-24 tracer run of the uniform parent. The paired G451 zoom
runs have separate jobs, solvers, and dependencies.
