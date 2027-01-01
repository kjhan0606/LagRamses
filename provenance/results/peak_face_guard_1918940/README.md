# MPI termination after a rejected face update

Grammar job 1918940 tested revision `2dc6a730ad989af43d33a03cba0f479361105fd2`
on two MPI ranks on different nodes. The [job](job.sbatch) first
reproduced the uniform parent executable byte for byte, then relinked
the executable with the diagnostic kernel. The [old](old_face.log)
and [new](guarded_face.log) kernels returned identical output for the
admissible test face.

For the rejection test, rank 1 waited at a barrier while rank 0
evaluated an expanding pair of states. Both initial densities were
1.01e-10. At a six-face CFL number of 0.74142, both candidate
densities fell to 4.04e-11, below the strict floor of 1e-10.
The [diagnostics](reject.log) show rank 0 calling MPI_Abort and the
other task terminating. The [Slurm record](accounting.psv) shows the
expected exit code 1 for step 2 and exit code 0 for the batch job.
The entire test took six seconds.

The [radius-24 run](../peak_z9_r24_fault_1894369/) used an older
kernel with insufficient information to identify the failed condition
at step 1431. The constructed face tests failure propagation only.
The density floor, energy check and passive density checks remain
unchanged. No production run used the new executable in this test.

We verified all entries in the build and parent manifests on Grammar
and compared the job script, test, kernel and MPI transformation with
the recorded revision. The build manifest includes the executable in
the original build directory. Run `sha256sum -c local.sha256` here
to check the compact records.
