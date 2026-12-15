# DDO 133 inclination interpolation

[Revision 1857ce7](https://github.com/kjhan0606/LagRamses/tree/1857ce7fc77a2e52d4788bf234a71724539b0756)
interpolates the six projected model velocities linearly in inclination
after reprojecting the mass maps and recomputing the gravitational field
at each node. Each inclination applies to all six rings. Only the marginal
speed errors and ring positions enter from the kinematic catalogue.

For each of 48 baryon configurations and nine halo offsets we whiten
the velocity vectors using the same assumed covariance as the
[discrete test](../ddo133_tiltfit_1753755/README.md).
Shared inclination gives a line segment of model differences on
each interval. We project the origin onto that segment. With separate
angles we examine every combination of intervals. The residual is
affine in two fractions between zero and one. We test the least
squares solution along with the four edge minima. If the unconstrained
minimum lies outside the box, an edge contains the constrained optimum.
Rank deficient cases also admit a boundary solution. The tests compare
160 cases to a bounded least squares solver, including zero length
and parallel segments. Every discrete distance must reproduce its
parent value within 1e-10 and the nested fits must respect distance
ordering.

The [summary](products/summary.csv) counts distances at or above
twice the 90th percentile of the standard normal. This corresponds
to 90 per cent optimal recovery of two fixed Gaussian alternatives
with equal prior probabilities. It is a conditional diagnostic for
each pair. Counts over the grid are sensitive to the sampling of
mass maps and halo parameters. They do not estimate a population
fraction or the evidence for either model. The [individual minima](products/pairs.csv)
include a minimizing angle for each curve. Interpolation does not
bound the behaviour of the actual solver between nodes.

## Grammar job 1753905

The 125 pc mesh uses nodes at 36.9, 38.9 and 40.9 degrees.
Allowing interpolated angles leaves all twelve threshold counts
unchanged. At zero ring correlation, shared versus independent
inclinations give 213 versus 22 of 432 for NFW and 431 versus
342 for DC14. For independent inclinations the largest decrease
in NFW distance is 0.1863 whitened units. At adjacent correlation
0.5 the corresponding NFW counts are 69 and zero. A more finely
sampled angle grid and a second spatial mesh are needed to check
the stability of these counts.
