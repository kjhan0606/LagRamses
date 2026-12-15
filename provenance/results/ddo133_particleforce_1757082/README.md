# Individual particle quadrupole recovery

Grammar 1757082 at 119d7aea completed in 33 s. The unbinned estimator
gives 1.208–1.213 times the expected RMS of the [four-zone
estimator](../ddo133_quaderr_1757070/README.md). The empirical RMS
over 64 draws per setting is 0.962–1.006 times the new prediction.
Use this larger error for the particle estimator under the adopted
sampling assumptions.

| Centre | Level | RMS / fitted halo quadrupole | RMS / remaining quadrupole difference | RMS / total monopole |
|---|---:|---:|---:|---:|
| P3 | 12 | 8.97% | 13.12% | 0.769% |
| P3 | 13 | 3.17% | 4.64% | 0.272% |
| Iorio | 12 | 8.62% | 11.26% | 0.759% |
| Iorio | 13 | 3.05% | 3.98% | 0.268% |

The isotropic core contributes 0.84–1.00 percent of the variance.
Mean adjacent correlations are 0.597–0.599 in the radial component
and approximately 0.983 in the tangential component. The interior
and exterior radial kernels change sign across the target radius,
whereas the tangential kernel is continuous. Keep cross-radius
covariance when forming any local contrast.

## Estimator

For centred particle coordinates in a fixed disc frame set
u = (x − i y)/r. For each midplane radius R the degree-two, order-two
force coefficients of a point source with mass m follow from the
Legendre expansion of its potential. Write b = 3 G m u²/4. The
radial and tangential coefficients are

    r ≤ R    b (−3, 2i) r²/R⁴
    r > R    b ( 2, 2i) R/r³.

An exactly central mass contributes zero. The radial component is
positive outwards. The angular convention is Re[c exp(2i phi)].
The implementation bins particles only at requested force radii and
takes cumulative interior and exterior moments. It verifies the
coefficients by Fourier projection of the differentiated Legendre
term for independent point sources and a nonmonotone list of radii.

## Validation

Use the [same monopole and four fitted zones](../ddo133_particles_1757052/README.md).
For each of two centres and two particle masses, generate 64 independent
Poisson realizations. Positions are uniform in volume within each
constant-density radial shell, with the specified angular modulation.
The central sphere is isotropic. No particles beyond 210 arcsec are
included. The zone boundaries affect the generating distribution only.
The force routine receives individual coordinates and masses.

The complex covariance sums the second moments of the individual
particle responses for Poisson counts. The angular expectation of
|15 u²/4|² is 7.5 for any imposed order-two contrast here. Twelve-point
Gaussian quadrature integrates the radial moments separately across
each density interval. Its mean kernel must reproduce each column of
the smooth four-zone Poisson response. The test checks Monte Carlo
bias and RMS and verifies positive semidefiniteness. The covariance
table orders radial coefficients first and tangential coefficients
second, each at 110, 121, 132, 143, 154 and 165 arcsec. It reports
E[delta g_i conjugate(delta g_j)] in ((km/s)²/kpc)².

A simulation can contain radial structure, angular substructure and
correlations outside the assumed distribution. The calculation omits
higher angular degrees, gravitational softening, exterior material,
uncertain centring and feedback. The ratio to the earlier forecast
combines changes in the estimator and the sampling assumptions.

[Summary](products/summary.csv) · [Covariance](products/covariance.csv)
