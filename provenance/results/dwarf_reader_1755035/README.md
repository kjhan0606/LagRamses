# Independent check of the dwarf parent reader

Grammar job 1755035 failed after lagRamses exited normally. Its
output_* check matched the regular file output_policy.txt. The
original FAILED marker and run directory are unchanged. The revised
check in e93528c pins the input manifest and log hashes, checks the
original executable and inputs, and rejects other output or backup
paths and HDF5 dumps. It passed on the archived run.

The single-rank reader loaded 134217728 particles, checked omega_b,
reported 16777216 grids at level 9 and passed both Morton checks.
Both base FFT solves completed. The first reported main step has
mcons=0 at printed precision. The final printed scale factor is
0.02208 despite nstepmax=0. No snapshot or backup was produced.
This verifies the reader only.

Cancelled dependency 1755064 was replaced by 1756340 (e93528c),
32 ranks on one Grammar node, 192 GiB and one hour. It rechecks
the archived reader and separate ID input before attempting 12
steps with levels 9–11, distributed FFT and no scheduled dumps.
The effective namelist path on execution is
/gpfs/kjhan/RAR_QUMOND/runs/dwarf_mpi_1756340/effective.nml.
