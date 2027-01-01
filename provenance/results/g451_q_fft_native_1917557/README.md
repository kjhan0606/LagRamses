# Shared QUMOND FFT setup with stellar and black-hole feedback

The [frozen comparison](../qumond_fft_pair_1917489/) exercised three
FFT layouts before testing the hydrodynamics. The G451 replay
then relinked only the composite solver and its runtime in the
verified birth-synchronization build. The patch targets that
build's original source files. The comparison used four MPI
ranks at the same placement and an identical effective namelist
in both arms.

Both MPI integrations in Grammar 1917557 completed eight updates
with exit status zero. Both ended with 65 stars and two black holes.
All stored attributes and discrete fields agreed. Across 250
datasets the largest peak-normalized floating difference was
(8.70\times10^{-15}). The 65 birth records matched in stellar ID,
proper birth time, and mass. The 18,981 black-hole accretion events
matched in cell and sink identity. The per-step, per-sink totals
for gross and net accreted mass and radiated energy agreed at
stored precision. All 20 publications met the (10^{-9})
relative residual criterion and used one FFT setup each.

The batch wrapper stopped at an exact-text check of the
accretion ledger. The independent [verification](verification.json)
compared the original HDF5 outputs and ledger records before
[removing the two temporary test dumps](temporary_cleanup.tsv).
The [accounting](accounting.psv) identifies both completed MPI
steps separately from the wrapper. The verifier now checks
discrete event identities and the numerical differences
independently.

The validated test binary and source checksums are stored in
`/gpfs/kjhan/RAR_QUMOND/builds/g451_q_fft_shared_1917557`.
The timing measurements cover a small hydrodynamic test. A
matched replay on the larger zoom mesh is needed to measure
its effect on the G451 production wall time.
