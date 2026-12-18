# Shared-node QUMOND startup comparison

Grammar job 1782433 is queued after the successful completion of calibrated
QUMOND job 1782177. It uses the same 1776581 executable and the same initial
gas fields and physics options. The only namelist changes limit the run to
one coarse step and suppress the step-eight checkpoint. The 80-rank request
has no explicit node count or exclusive-node option. The launch refuses to
run unless Slurm has placed the ranks on at least two nodes.

The effective namelist is created at
`/gpfs/kjhan/RAR_QUMOND/runs/peak_shared_mpi_step_1782433/effective.nml`
when the job starts. It requests `noutput=1`, `aout=1.1`, `tout=1e100`,
and `foutput=fbackup=1e9`; no full dumps or backups are expected. The job
requests 8 GiB per rank, at most three hours, and reserves an 8 GiB log
budget. It checks for at least 16 GiB of free storage before execution.

The analysis compares first-step gas mass, energy, tracer masses and three
published global RMS accelerations against the 16-rank reference, and checks
the two Poisson residuals. The predeclared relative tolerance for these global
comparisons is 2e-5. These statistics cannot by themselves establish local
force convergence, restart equivalence, or feedback accuracy. No result is
claimed before the job completes and its output is inspected.

Job 1782430 was the initial pending submission. It was cancelled before
starting after a missing Python import dependency was identified; 1782433
uses the self-contained comparison from commit `6bc9f9fc`.
