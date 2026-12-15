# Sampling the DDO 133 halo force

Grammar job 1754903, revision 1fa6e1c. The input is the
[four-zone fitted halo](../ddo133_quadrupole_1754656/README.md).
The fit uses QUMOND forces, so it cannot serve as an independent cosmological
prediction. No velocity measurements enter. The nine geometries reuse the same galaxy.

## Estimator

Consider a Poisson sample of equal particle mass m in the model annulus.
For particle direction u let w = 3.75 (u_x − i u_y)². The expectation is
the local complex contrast c, and E|w|² = 7.5 since the quadrupole integrates
to zero against the azimuthally invariant squared modulus. A source at s
contributes G m w times the following radial and azimuthal force coefficients
at radius R, with positive radial acceleration pointing outwards.

- For s < R the pair is (−3, −2i) s²/(5 R⁴).
- For s > R the pair is (2, −2i) R/(5 s³).

For each component K, the complex mean squared error is
7.5 G² m ∫ |K|² dM. The code integrates over the piecewise constant density
and checks the variance against analytic primitives and the mean against
the original force solver. The first attempt (1754897) caught a reversed
azimuthal sign in the new estimator and stopped before producing results.

## Interpretation

The gap is the norm of the complex radial and azimuthal m=2 force left
after subtracting the Newtonian baryon field and fitted halo from QUMOND.
The global ratio uses sums of squared norms over 147 equally spaced radii
before taking the square root. The peak ratio tests each radius separately.
The radii are correlated. One third is an illustrative precision target,
not a significance threshold. Force units in [the level 12 profile](products/level12.csv)
are (km/s)²/kpc. Levels refer to initial particle spacing in the 25 Mpc/h
box and differ from the late-time mesh refinement level. The calculation
excludes particles outside the annulus, other harmonics, force softening,
mesh errors, substructure and baryon response. It does not test AMR convergence.

## Result

At level 12 (24,891 solar masses per CDM particle), the expected rms
sampling error is 9.6–10.2% of the global gap. Even the least populated
zone has an expected 7,652–8,360 particles across the nine geometries.
Yet views 3, 4 and 5 exceed one third at four, three and five radii,
respectively. The worst ratio is 42.5% at 138 arcsec, exactly a fitted
zone boundary. Check sensitivity to movable boundaries before interpreting
this location physically. At level 13 the rms falls by sqrt(8) and the
worst local ratio is 15.0%. Use level 12 as a reference and compare a
finer particle realization at fixed force resolution separately from
varying mesh spacing at fixed particle mass. The level 13 calculation here
is a mass scaling only. It does not supply the required high-k initial modes.

[All estimates](products/summary.csv) · [Existing zoom inventory](../ddo133_zoom_budget_1754830/README.md)
