# Initial gas correlations across scales at the l_PP site

Grammar 1775708 used the paired [L13 MUSIC inputs](../peak_pilot_l13_1775518/)
at z = 99 before either gravity solver acted. The aperture radii of
two and four parent cells correspond to 0.78125 and 1.5625 comoving
Mpc/h. Both models use identical coordinates, masks and white noise.
The Q branch uses the adopted baryon-only GR seed. The L branch uses
the baryon fields of the LCDM seed, excluding the CDM particles.

We check the mass of each aperture and reproduce its [flux through
the boundary](../peak_pilot_l13_flux_1775524/) by summing the local
negative divergence of (1 + delta) times peculiar velocity relative
to that aperture's mass-weighted bulk. The rate uses physical cell
widths and units of inverse Myr. A positive value denotes compression.
This statistic includes advection relative to the chosen bulk.

We centre the L13 fields on each aperture's volume mean. We repeatedly
average over eight siblings and subtract the parent average from each
child. Levels 9–13 give these within-parent differences. Level 8 gives
the remaining variation between parent cells. All levels come from
the finest input. They do not compare separate MUSIC realizations.
The cell widths label spatial averages, not disjoint Fourier bands.
We verify that the six components reproduce each variance and each
cross covariance. The velocity correlation sums component products
before normalizing. The rms columns give dimensionless density contrast,
velocity in km/s and compression per Myr. The fraction columns refer
to the corresponding field variance within the same model and aperture.
The input manifest refers to the original run directory on Grammar.

## Spatial correlations at the two ends of the hierarchy

| Radius (comoving Mpc/h) | Level | Density | Velocity | Compression |
|---|---|---:|---:|---:|
| 0.78125 | 8 | −0.6595 | 0.3966 | −0.6472 |
| 0.78125 | 13 | −0.00246 | 0.1328 | −0.00144 |
| 1.56250 | 8 | −0.3202 | 0.2982 | −0.3114 |
| 1.56250 | 13 | −0.00063 | 0.0772 | −0.00054 |

In the larger aperture L13 contributes 0.00779% of the initial
density variance in Q and 28.13% in L. The corresponding compression
fractions are 0.00779% and 31.90%. Agreement of the random inputs
therefore does not imply that the two gas fields begin with matched
small-scale structure. These are volume statistics at a selected
site in a single realization. They do not measure Fourier phase
correlation, the response to gravity, or the frequency of galaxy formation.
