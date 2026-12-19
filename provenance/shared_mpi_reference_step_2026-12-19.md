# Shared-node QUMOND startup comparison

Grammar job 1782433 used the same 1776581 executable and initial gas fields
as calibrated QUMOND job 1782177. It failed during initialization because
the fixed global grid allocation of 40 million gave approximately 500,000
grids per rank at 80 ranks. One rank requested 1,136,228. The error was a
fixed per-rank grid-capacity failure, not evidence of an MPI transport fault.
The job wrote no checkpoint.

Replacement 1782719 keeps the same physical setup, limits the run to one
coarse step, suppresses the step-eight checkpoint and increases `ngridtot`
to 200 million. That restores approximately 2.5 million slots per rank,
matching the original 16-rank reference's nominal fixed capacity. It requests
80 ranks with no explicit node count or exclusive-node option, and refuses
to run unless Slurm has placed ranks on at least two nodes.

The effective namelist is created at
`/gpfs/kjhan/RAR_QUMOND/runs/peak_shared_mpi_step_1782719/effective.nml`.
It requests `noutput=1`, `aout=1.1`, `tout=1e100`,
and `foutput=fbackup=1e9`; no full dumps or backups are expected. The job
requests 16 GiB per rank, at most three hours, and reserves an 8 GiB log
budget. It checks for at least 16 GiB of free storage before execution.

The analysis compares first-step gas mass, energy, tracer masses and three
published global RMS accelerations against the 16-rank reference, and checks
the two Poisson residuals. The predeclared relative tolerance for these global
comparisons is 2e-5. These statistics cannot by themselves establish local
force convergence, restart equivalence, or feedback accuracy. No result is
claimed before the job completes and its output is inspected.

Job 1782430 was the initial pending submission. It was cancelled before
starting after a missing Python import dependency was identified. The
replacement uses the self-contained comparison from commit `6bc9f9fc`.
The resumed calibrated segment is 1782728; it waits for the replacement
MPI check and restart 1782448. Its script publishes the verified output
at the unused former 1782466 path for pinned downstream consumers, with
the actual job and superseded ID recorded in `origin.txt`.
