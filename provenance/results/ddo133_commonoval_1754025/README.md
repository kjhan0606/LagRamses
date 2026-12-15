# A common halo potential across 18 DDO 133 tests

Grammar job 1754025 used [revision 891db79](https://github.com/kjhan0606/LagRamses/tree/891db79b9db66967ca76c391244d19732a22e277).
The [parent experiment](../ddo133_support_1754018/README.md)
allowed an independent oval and tidal term in every fit. Here we
choose one pair of complex potential coefficients for each of the
54 configurations. The same coefficients apply across the three
pressure levels, three meshes and two synthetic beams. The spherical
halo, baryon configuration and response parameters remain fixed.
The free fifth harmonic and the first harmonic nuisance terms are
projected out separately for each test.

For one configuration let d_j be the norm of the projected QUMOND
minus halo difference in test j divided by twice the 90th percentile
of a standard normal. The units are km/s per measured coefficient.
We minimize the maximum d_j over the 18 tests. We constrain the
added force to 10 per cent of V²/R and the sum of the m = 2 and
m = 4 velocity amplitudes to 20 per cent of V at every ring and
support level. V includes the adopted background pressure support.

The solver bounds each squared d_j by a common variable and minimizes
that variable under convex quadratic constraints. A feasible potential
bounds the optimum from above. Nonnegative multipliers on the squared
distances sum to one. Minimizing the resulting quadratic Lagrangian
gives a lower bound. We replay the predicted speeds using the named
halo and potential and compare with all parent spherical distances
and separate fit lower bounds. The [fits](products/common.csv) list
the brackets and potential amplitudes. The [summary](products/summary.csv)
counts cases by family.

At 1 km/s independent Gaussian noise per measured coefficient, a
single fitted potential per configuration reduces recovery below
90 per cent simultaneously in all 18 tests for all 33 NFW and 15
of 21 DC14 cases. For the remaining six DC14 cases any feasible
common potential leaves at least one test at or above the threshold.
The strongest such lower bound corresponds to about 1.062 km/s.
The lower and upper thresholds differ by less than 2e-15 km/s
in the numerical outputs. Physical uncertainties dominate.

The six cases do not guarantee discrimination across the entire
grid. In fact the independent fits already give a counterexample
to uniform separation in each case. The 18 tests describe alternate
assumptions for a single galaxy and include mutually exclusive
pressure choices. A different fitted potential is allowed for each
source and halo assignment. The analysis neither recovers the true
halo shape nor uses the observed velocities. It treats a smooth
annular quadrupole as a perturbation and omits pressure perturbations,
a live halo response and measured noise covariance.
