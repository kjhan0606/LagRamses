# DDO 52 QUMOND sensitivity to an imposed Newtonian external field

Grammar job 1767487 completed in 28 s with exit code 0 and peak RSS
2,084,432 KiB. It uses the natural- and robust-weighted DDO 52 atomic-gas
maps, the fixed stellar map, and the same periodic 64 kpc box and 256³
grid as the reference comparison. The gas and stellar distributions,
ring definitions, and nominal spherical NFW model are held fixed. The
reference solver computes the Newtonian baryonic field, adds the
specified uniform Newtonian external vector in the nonlinear QUMOND
source, and solves the phantom-density Poisson equation. The uniform
centre-of-mass acceleration is excluded from the internal force. The
CSV case named `isolated` denotes zero imposed external field in the
periodic box and does not mean an isolated-boundary calculation.

We compare external Newtonian accelerations of 0.001 and 0.01 times a0,
each along the disc normal or the positive major axis. These values are
sensitivity cases, not an independently measured external field or a
probability distribution. The quoted external accelerations are
Newtonian inputs to QUMOND and should not be identified with the total
MOND external acceleration. The 36, 72 and 108 arcsec full-ring
log-acceleration bend of QUMOND changes by at most 0.0119064 dex from
its zero-external-field value. For both maps and all four external
cases, the full-ring QUMOND-minus-nominal-NFW difference remains negative.
The largest absolute change in a one-sided major-axis sector bend is
0.0638039 dex, for the natural map with a 0.01 a0 field along the
positive major axis. Sector medians remain conditional on the chosen
sky geometry and are not beam-convolved streaming measurements.

The sensitivity is conditional on the source maps, scale heights,
zero-field versus specified uniform Newtonian external vectors, periodic
box, nominal NFW halo and sector definitions. It is not a measurement
of the local environment, a population prediction, a bound on isolated
boundary errors, or a fit to a rotation curve. No observed velocities,
snapshots, or backups enter the calculation. The prior box test and
spatial grid comparisons address separate numerical questions.

Reproduce `summary.json` with `python3 summarize.py` in this directory.
The original job inputs and outputs are checked by `results.sha256`
under `/gpfs/kjhan/RAR_QUMOND/analysis/ddo52_external_field_1767487`.
`archive.sha256` verifies this compact copy from the repository root.
