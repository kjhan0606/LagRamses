# Constant external-flux experiment

Grammar 1765834 relinked the Group 434 MPI FFT executable in isolation.
The test subtracts the MOND flux of the imposed uniform background
before summing the face fluxes. The divergence of a constant flux on a
closed finite-volume cell vanishes. Subtraction removes the large
common component before accumulation. The experiment leaves both
the Poisson equation and the 1e-12 phantom imbalance limit intact.
For zero imposed field the original arithmetic branch remains.

Grammar 1765837 reran the three directions on both resolutions at
the weak 1e-4 density contrast. The native 64³ oblique case previously
stopped before publication. The experimental executable measured
a first-publication phantom imbalance of 1.310e-15 at that angle.
The gain of 1.6666666773 agrees with the expected 5/3 at a fractional
difference of 6.36e-9. All six weak gain errors are below 9.02e-9.

Grammar 1765838 reran the stronger 1e-3 control on the same six grids
and orientations. Compared to the original build in Grammar 1765807,
the largest fractional change in a measured first-harmonic gain was
2.45e-14. Both runs used the same GRAFIC generator and units. The
[comparison table](comparison.json) gives the initial conservation
ratios and gains for both amplitudes.

The isolated arithmetic experiment does not modify the checked-in
production Fortran or the binary of any running zoom. The tests
use a uniform periodic grid. An occupied AMR interface and tests
of flux closure under repartition are required before adopting
the change in production. The raw outputs remain in the Grammar
run directories identified by the Slurm IDs.
