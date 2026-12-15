# Can six measured radii distinguish a steady twofold flow?

Grammar 1756568 (9379c427) used the two double-stride UGC 07524
patterns from [the prescribed radial profile](../sparc_steady_1756543/README.md).
The first-harmonic profile is now free between samples. Both patterns
share their first three radii. This calculation reads no observed
velocity and makes no inference about a real streaming amplitude.

The radial amplitude U is a sum of 24 Gaussians multiplied by radius
and divided by each centre radius. Centres are equally spaced across
the sampled interval extended by one median within-triplet spacing
at each end. The Gaussian widths are 0.25 and 0.50 times that spacing.
We set V=(R Σ U)'/(2 Σ) analytically. A weighted QR factorization
minimizes the integrated squared amplitudes of U and V among fits to
the beam-convolved circular target at the six radii. The two fitted
sets comprise cosine orders (1,3) or (1,3,5), with 12 or 18 constraints.
The reported energy_ratio is the integral of R Σ (U²+V²) divided by
that of R Σ B² over 0 to 14 kpc. Multiply by one half for the actual
angularly averaged perturbation energy ratio. Peak denotes the largest
absolute in-plane component in units of the circular input peak at the
sampled rings. This is an energy minimum within a specified radial basis,
not a lower bound on peak speed for all possible flows.

The fit used 64 azimuths, six beam samples per sigma and 1 pc radial
interpolation. The validation used 96, eight and 0.5 pc without refitting.
All 64 cases have full row rank. The largest fitted coefficient error
on the refined quadrature is below 1.77e-5 in injection units.

| Beam | Fitted orders | Peak range | RMS mismatch at five midpoints in orders 1 and 3 |
|---|---|---:|---:|
| 10 arcsec | 1,3 | 14.61–17.86 | 3.325–4.019 |
| 10 arcsec | 1,3,5 | 14.85–18.24 | 3.160–3.709 |
| 30 arcsec | 1,3 | 13.75–22.10 | 1.153–1.738 |
| 30 arcsec | 1,3,5 | 169.7–385.4 | 0.991–1.627 |

Thus the finite-ring match is possible mathematically. It uses large
in-plane amplitudes and fails to reproduce the circular target between
samples. Momentum balance, self-gravity, measured tracer structure and
a noise covariance are still absent. The midpoint test concerns these
specific fitted functions. It cannot establish uniqueness after refitting.

[Fit diagnostics](cases.csv) · [Radial differences](profiles.csv)
