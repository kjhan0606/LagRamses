# Phase and quadratic advection in DDO 133

Grammar job 1754077 used [revision 30b7ae5](https://github.com/kjhan0606/LagRamses/tree/30b7ae510e7e5989de1684697f962153bfb6b4d0).
The [six flagged comparisons](../ddo133_domain_1754053/README.md)
share a single QUMOND field. The calculation retains the same six spherical DC14
assignments, pattern speed of 10 km/s/kpc, drag of 0.5, and both
quadratic log density fits at an assumed dispersion of 8 km/s.
The 11 arcsec calculation must reproduce the previous amplitude sums.
The 5.5 and 1 arcsec calculations resample the same fields before
differentiating, then return to the original six rings. Finer sampling
does not improve the spatial resolution of the gravity mesh.

## Phase

Let U_m contain the complex radial and tangential velocity amplitudes.
We sum the real parts of U_m exp(i m φ) for m = 2 and 4 at 2048
azimuths. The [ring table](products/rings.csv) gives the sampled peak
of the vector norm divided by the background rotation speed V. The
continuous peak lies at most half an angular step from a sample.
Project the field onto its unit direction at the maximum. The scalar
derivative vanishes there and the absolute second derivative is
bounded by the sum of m² times the norms of U_m. The upper column
adds the resulting Taylor bound to the sampled peak. The envelope
column retains the original sum of norms divided by V.

## Omitted terms in the Euler equations

For the real radial and tangential perturbations u and w the quadratic
convective terms are

    A_R = u ∂R u + w (∂φ u − w) / R
    A_φ = u ∂R w + w (∂φ w + u) / R.

A test verifies cancellation for uniform Cartesian streaming. The force
ratio is the angular RMS norm of the two terms divided by the angular
RMS norm of the imposed m = 2 and 4 gravitational forcing. The
monopole is absent from this denominator. For the first correction
the code solves the original damped equations with the negative Fourier
components of A as the forcing. Only m = 2 and 4 project onto
intrinsic line-of-sight order three. Direct angular projection checks
the complex sign and normalization. Velocities are in km/s.

The [separation table](products/separation.csv) compares the six-ring
complex third harmonics before beam convolution. The relative shift
is the norm of the difference between the two corrections divided
by the norm of the original difference. The corrected column gives the norm after the vector change. No halo oval is fitted.
No observed velocities are used. The diagnostic omits perturbed
pressure, density evolution and feedback of higher orders. Large
corrections indicate a need to test the response model. A truncated
series alone cannot validate the nonlinear flow.

## Results

At 132 arcsec on the fine mesh with 11 arcsec spacing, the QUMOND
velocity envelope reaches 21.13% of V for the six-ring pressure fit.
Accounting for phase gives a peak of 15.40%. The wider fit gives
20.98% and 15.23%, respectively. The [summary](products/summary.csv)
bounds the peak below 18.43% across the six QUMOND rings, both fits,
three gravity meshes and three radial spacings. The envelope alone
therefore overstates the speed relevant to the nominal 20% screen.

The acceleration test gives a separate warning. For the six-ring fit
on the same fine mesh at 11 arcsec spacing, the quadratic RMS reaches
20.27% of the imposed asymmetric forcing at 132 arcsec and 53.09%
at 165 arcsec. Across the twelve fine-mesh comparisons at this spacing,
the third-harmonic difference vector changes by 50.9–56.4% of its
initial norm. The norm itself spans 3.59–3.77 km/s before correction
and 3.30–3.61 km/s afterwards. Across all 108 comparisons the relative
vector shift spans 48.9–57.9%.

Phase information matters for a radial template test even when the
norm changes little. The linear template needs a nonlinear response
check before use in gravity inference. The six halo assignments share
one galaxy and cannot establish a population trend.
