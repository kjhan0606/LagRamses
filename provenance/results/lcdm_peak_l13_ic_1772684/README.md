# Matched z=99 initial conditions for the QUMOND-selected peak

Grammar 1772684 completed in 11 min 37 s at 1406a437. MUSIC wrote
10,436,655,148 bytes including its caches and diagnostics in
/gpfs/kjhan/RAR_QUMOND/initial_conditions/lcdm_peak_l13_ic_1772684.
The L8 through L13 noise files match QUMOND 1768731 byte for byte.
The paired GRAFIC masks agree cell by cell after checking the grid
dimensions, offsets, cell sizes and epoch. The L13 mask marks 30,114,000
cells. The cosmological density parameters differ as intended.

The original LCDM table ended at 1525.20 h/Mpc, below the L13 corner
at 1783.04 h/Mpc. CAMB run 1772665 reached 1900.51 h/Mpc. Its comparison
failed because only 1554 of 1748 original nodes were exactly coincident.
The second job reused the hashed table and evaluated signed amplitudes
on all 1748 original nodes by PCHIP in log k for comparison only. MUSIC
read the unmodified extended table. Over the overlap above the box
fundamental the largest relative L2 difference across both species and
both fields was 3.91e-7. The overlap test does not constrain accuracy
in the newly added band.

The same noise and geometry allow a comparison at fixed initial position.
They do not establish a shared nonlinear descendant or force convergence.
The QUMOND diagnostic assumes a baryon-only GR transfer and a Lambda-like
background. No RAMSES evolution or snapshots are included here.
