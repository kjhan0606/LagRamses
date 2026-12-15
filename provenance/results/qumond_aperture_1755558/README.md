# Why the stellar velocity test changes with resolution

Grammar 1755558 used 3f34531 and the [live cases](../qumond_livepad_1755533/README.md).
At step index 2 the position and post-kick velocity of each pre-existing
star were matched by ID to the post-return mass. Stars born later in that
step were excluded. Reconstructed component dispersions agree with all
ten logged stellar site records to relative tolerance 1e-7. The code
requires a maximum Cartesian dispersion strictly above 20 km/s in a
density-selected grid of eight cells.

The common cube [0.5,0.5625) along each axis is 20.095 proper kpc across
at a=0.02009458 in this synthetic 16 Mpc box. It contains 16 stars in
each L5 run and 128 in the L6 run. The original and extended L5 grids
have x dispersions of 100.80 and 100.97 km/s. The nested L6 sample gives
101.73 km/s when pooled. On its eight native half-width grids the maximum
component ranges from 10.89 to 11.36 km/s. All eight fail the velocity
criterion. Pooling those same stars reverses this part of the decision.

The mass-weighted covariance equals the mean within-grid covariance
plus the covariance of grid mean velocities. The latter accounts for
98.865 percent of the pooled x variance. In this imposed counterflow
the larger region mixes coherent streams. Its larger dispersion need
not measure local random pressure support. These data isolate a scale
effect on the stellar criterion. They do not establish which aperture
is physical, or predict a birth time after changing the full gas, Jeans
and exclusion checks. The production prescription was left unchanged.

[Covariance decomposition](aperture.json)
