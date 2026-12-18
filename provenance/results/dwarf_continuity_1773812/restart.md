# Recovery after the 48 hour limit

Grammar 1756863 reached main step 1389 before TIMEOUT. The last complete
checkpoint remains number 3 at step 1374. The old continuation would reject
the Slurm error line for the time limit. Revision 0b1b80fc requires the
accounting state TIMEOUT and recognizes only that exact line once. Tests
on the parent log accepted it and rejected extra errors including MPI
abort, NaN, multigrid failure and an unrelated scheduler error.

Restart test 1773888 uses /gpfs/kjhan/RAR_QUMOND/runs/dwarf_restart_gate_1773888/effective.nml.
It restores 32 ranks onto 24 and advances one coarse step with no new
snapshots. The verified schedule has noutput=1, aout=1.1, tout=1e100,
foutput=fbackup=1e9 and nstepmax=1375. The scheduled continuation 1774077
depends on its success and targets a=1.0 with one optional USR1 checkpoint.
It checks /gpfs/kjhan/RAR_QUMOND/runs/dwarf_z0_resume_1774077/effective.nml
before launch. Each new dump is estimated at 25.9 to 35 GB with 169 TiB
available at submission. The old pending 1773893 was cancelled and Slurm
cancelled 1773894 through 1773899. Replacement dependencies verified in
squeue are catalogue 1774078, trace 1774079, overlap 1774080, pair check
1774081, zoom regions 1774082 and aperture 1774083. These are job IDs,
not evidence of successful execution.
