# Sensitivity of the steady-flow comparison to beam correlations

Grammar 1756601 (66320d32) refitted both double-stride UGC 07524
test patterns at 30 arcsec. We used 24 radial functions with width
0.25 times the median within-triplet spacing, then 48 with widths
0.125 and 0.25. The matching independent-error cases reproduce
[the earlier relative scores](../sparc_bounded_1756579/README.md).
The two geometries share their inner triplet and are development cases.

Each fit minimizes the norm of the residual after whitening. Trial
radial covariance is either the identity or

    C_ij = 0.05 δ_ij + 0.95 exp[−2 ln(2) (ΔR_ij / FWHM)²].

The latter uses the overlap of two Gaussian beams plus a 5% independent
variance term. The radial FWHM is the sky width at 4.74 Mpc for major
or that width divided by cos(46°) for minor. The same covariance is
used for each harmonic with no cross-order terms. Both the covariance
and the energy budgets are hypothetical. In particular, the radial
coefficients need not have independent first and third harmonics
when the measured mask or beam is asymmetric.

## Absolute whitened residual norm at the energy limit of 16

| Trial covariance | Six radii, orders 1 and 3 | Eleven radii, orders 1 and 3 |
|---|---:|---:|
| Independent | 0.215–0.288 | 0.359–0.505 |
| Major-axis overlap | 0.238–0.337 | 0.353–0.492 |
| Minor-axis overlap | 0.305–0.444 | 0.509–0.659 |

At the same energy limit the order 1 fits alone leave less than
0.000001 in all configurations. At 256 times the circular perturbation
energy even the six-radius joint residual falls below 0.000006.
The eleven-radius joint residual stays above 0.327 across the tested
covariances and radial bases. Each range covers 24 deterministic cases.
The norm includes more coefficients for eleven radii. It is neither
an RMS nor a significance measured from observations. The absolute
scale corresponds to a unit injected peak and unit marginal error.

This supports retaining both angular components and interleaved
samples in a forward model. It does not demonstrate that the observed
cube has sufficient signal or that these moments select a gravity law.
A real test must propagate the actual gas map, velocity extraction,
mask and covariance, including cross-harmonic errors, through both
gravity predictions. A covariance overlap model alone cannot do so.

[All 864 fits](weighted.csv) · [Ranges](ranges.csv) · [Sample history](../rar_validation_roles_20261215/README.md)
