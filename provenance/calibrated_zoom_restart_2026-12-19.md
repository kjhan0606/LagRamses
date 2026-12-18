# Calibrated QUMOND zoom restart check

Grammar job 1782448 waits for calibrated reference job 1782177 to complete
successfully. It uses that job's executable and step-eight HDF5 checkpoint,
and advances one step with the same QUMOND, hydro, cooling, and secant-guess
settings. The job reuses the established pilot restart audit to compare the
restart clock, RMS gravitational acceleration, gas and tracer inventories,
and cooling-stage inventories with step nine of the continuous calculation.
It also checks all rank logs for cooling and solver failures. Passing the
global checks does not prove cell-by-cell agreement, feedback behavior after
stars or black holes form, or later-time convergence.

The batch request has 16 MPI ranks, 20 GiB per CPU, a two-hour limit and no
explicit node-count or exclusive-node directive. It creates the effective
namelist at `/gpfs/kjhan/RAR_QUMOND/runs/peak_calibrated_resume_1782448/effective.nml`
when the job starts. It sets `nrestart=1`, `nstepmax=9`, `noutput=1`,
`aout=1.1`, `tout=1e100`, and `foutput=fbackup=1e9`. The checkpoint directory
is linked, and the HDF5 restore opens its data file with `H5F_ACC_RDONLY_F`;
no new snapshot or backup is intended.
The job checks the original checkpoint hashes before and after execution,
and allows at most 2 GiB for its own logs and diagnostic files.

The job has not run. Its inputs, clock, solver settings and outputs must be
inspected after completion before treating the restart as verified.
