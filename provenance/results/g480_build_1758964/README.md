# Close the Group 480 force sample before the first clock advance

The [first probe build](../g480_build_1758900/README.md) compiled successfully but Grammar 1758919 stopped on the expansion-factor guard. The first fine step occurred at coarse counter zero. Waiting for the coarse counter to change left the initial collector active at the second fine solve. No force measurement from that attempt is used. Its dependent analysis 1758944 was cancelled.

At ca68547f the [instrumentation](../../tools/g480_probe.py) calls g480_flush before testing for a change of coarse counter. The first call to update_time now closes the sample before advancing t or aexp. The check that all particle accelerations belong to the initial expansion factor remains exact. Subsequent calls return immediately after the diagnostic arrays have been released. The separate active particle census still uses coarse counter changes.

The [build](job.sbatch) uses source 9caad937 and the same MPI labelling and force reduction. Full files are in `/gpfs/kjhan/RAR_QUMOND/builds/g480_reader_1758964`. The input, binary and source hashes appear in [artifacts.sha256](artifacts.sha256).
