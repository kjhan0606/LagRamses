# Reproducible MPI FFT executable for the Group 434 checkpoint

Grammar job 1763875 reproduced the saved Hilbert-restart executable
from the original link command and object files. Its SHA-256 is
b04d2f24d6640fe47a4517b4f8e1fe53ef428ac505ea2e601c8d5dd6de60c440.
The original and relinked reference binaries agree byte for byte.

The alternative executable changes only qumond_composite.o. Its source
matches the version already tested in the two-node small-box stellar
and black hole run. The object refers to the FFTW MPI transform symbols.
The first attempt, 1763872, reproduced the reference binary and stopped
during compilation because the isolated directory lacked the original
MPI Fortran module search path. The second job added that path.
Neither build evolves a system or writes a snapshot.

Grammar job 1763876 is a one-step replay of checkpoint 1763642 with
the same namelist, node grammar066, sixteen ranks and timestep cap as
the replicated job 1763643. It requires the completed build and
reference restart. The new job reads the existing HDF5 snapshot and
writes no new snapshots or backups. The compact output budget is
256 MiB. The replay compares Poisson residuals, integrated diagnostics,
and total application elapsed time for the two FFT implementations.
It does not provide resolved acceleration errors or a scaling curve.
