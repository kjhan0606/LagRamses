# Full CPU link after adding the distributed QUMOND operators

Grammar job 1762512 compiled and linked the RAMSES CPU executable with
the new composite operator and the MPI module. The job reused the
verified build from job 1760792 and recorded the changed source and
inherited objects. The full source and hash manifests remain under
`/gpfs/kjhan/RAR_QUMOND/builds/qumond_mpi_1762512`.

Both fixed-epoch regression passes succeeded with the FFT base correction
enabled. The regression includes a weak primordial density contrast
and force publication on 25600 leaf cells across three levels. The job
kept the normal serial force publication path and generated no simulation
snapshots. The separate [partition test](../qumond_mpi_1762513/README.md)
evaluates the new MPI operators.
