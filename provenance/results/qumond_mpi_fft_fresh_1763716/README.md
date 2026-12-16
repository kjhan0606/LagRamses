# Black hole seeding and feedback with the MPI FFT

Grammar job 1763716 compared the same compiled solver at one rank with
replicated FFT against four ranks across two nodes with the distributed
FFT enabled. Both members completed eight synchronized steps of the
periodic three-level gas fixture. Both seeded one black hole in the third
step and matched the 10,545 accretion records and 70 AGN heating records.

Gas removal, black hole mass gain, and AGN heat agree to rounding precision.
The largest relative Poisson residual is 9.70e-10 in each member.
The run keeps the mesh fixed. The comparison verifies the integrated source
updates across hosts and does not measure the FFT speed in Group 434.
The job wrote no snapshots or backups.
