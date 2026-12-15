# DDO 133 quadrupole force precision

Grammar 1757070 completed in 5 s. For the six spectral test radii,
the expected RMS error from particle sampling alone is small compared
to the residual quadrupole in this constructed model.

| Centre | Level | Relative to fitted quadrupole | Relative to residual | Relative to total monopole |
|---|---:|---:|---:|---:|
| P3 | 12 | 7.40% | 10.82% | 0.634% |
| P3 | 13 | 2.62% | 3.82% | 0.224% |
| Iorio | 12 | 7.14% | 9.32% | 0.628% |
| Iorio | 13 | 2.52% | 3.30% | 0.222% |

The weakest P3 shell has a 22 percent relative coefficient error at
L13, but its field norm is only 5.9 percent of the fitted halo
quadrupole at the six radii. At the Iorio centre the corresponding
field fraction is 27.9 percent. Omitting this zone changes the residual
norm by −1.6 and +9.6 percent respectively. The original objective
fits all 147 radii, so removing a component can improve a subset.
Retain all four zones and compare forces at matched physical radii
in evolved systems. These results motivate an L12 versus L13 test
and do not establish convergence of either zoom.

## Method

The [particle forecast](../ddo133_particles_1757052/README.md) gives
the mean squared error of each complex coefficient. Holding the
spherical density fixed, the [Poisson solution](../ddo133_quadrupole_1754656/README.md)
is linear in these coefficients. With independent draws in disjoint
shells, the expected squared norm of the field error is the sum of
the squared column norms of the response matrix weighted by the
corresponding coefficient variances.

The field vectors contain both radial and tangential complex amplitudes.
The denominator halo is the fitted quadrupole, residual is the QUMOND
minus Newtonian baryon quadrupole after removing the fitted halo term,
and total is the inward QUMOND monopole. The weak column refers to
the shell with the smallest absolute density coefficient. Omission
sets that coefficient to zero with the other three unchanged.

All uses 147 equally weighted radii at 64–210 arcsec. Outer uses six
positions at 110–165 arcsec. Finite particle errors in the monopole,
within-zone radial structure, centre, external tides, softening and
higher multipoles are outside this conditional sampling calculation.
An evolved zoom still needs a measured convergence test.

[Table](products/errors.csv)
