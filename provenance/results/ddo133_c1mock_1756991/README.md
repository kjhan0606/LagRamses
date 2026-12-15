# Can the local first harmonic identify the injected model?

Grammar 1756991 at 404be7df. No row clears both proposed targets.
Most trials admit both models. Few wrong-only decisions therefore do
not establish reliable discrimination. Keep the observed speeds withheld.

| Input | Age (Myr) | Correct only | Wrong only | Both | Neither |
|---|---:|---:|---:|---:|---:|
| QUMOND | 35 | 12 | 6 | 540 | 18 |
| QUMOND | 85 | 116 | 0 | 436 | 24 |
| Spherical | 35 | 11 | 7 | 544 | 14 |
| Spherical | 85 | 13 | 7 | 545 | 11 |
| One zone | 35 | 8 | 5 | 544 | 19 |
| One zone | 85 | 6 | 8 | 549 | 13 |
| Four zones | 35 | 10 | 9 | 540 | 17 |
| Four zones | 85 | 3 | 16 | 540 | 17 |

## What was tested

The [injections](../ddo133_quadnoise_1754679/README.md) match the mean
radial force of QUMOND with a nonnegative spherical shell profile. The
Newtonian alternatives include that profile alone, a one-zone quadrupole
and a four-zone quadrupole. They are constructed stress tests. No frequency
of these configurations in ΛCDM is assumed. The mocks reuse smoothed H I
brightness, simulated streaming velocities, pressure, beam mixing, spectral
fits and observed off-source noise. This analysis reads only the synthetic
fit archive, verified by SHA-256.

Use the first cosine coefficient of the line-of-sight velocity at 110,
121, 132, 143, 154 and 165 arcsec. Form the four overlapping middle minus
endpoint-mean contrasts of twice log10 C1. For differences at fixed radii,
the log radius term and a common algebraic RAR reference cancel. A linear
log-speed trend in radius cancels too. This cannot measure absolute RAR
agreement. The script tests invariance to a synthetic affine log-speed
shift. Adjacent rings are beam correlated.

Hold out each noise corner in turn. Within each weighting use 60 Myr
injections from the other three corners for calibration. Estimate a
pooled covariance from deviations centred within each of the six
centre-by-model groups and mix 10 percent of its diagonal into the
estimate. This fixed regularization is a design choice. Whiten all
contrasts and take the nearest template per family over two centres
and twelve ages from 10 to 120 Myr in 10 Myr steps. A family accepts a
trial up to the largest within-group 104th sorted distance out of 108
calibration placements. The four-zone halo is excluded from templates
and calibration. Test only 35 and 85 Myr, which are absent from the
template library. The classifier sees shuffled vectors without truth
labels, then the keys are restored for scoring.

The [Astra proposal](../astra63_direction_20261215/README.md) motivates
the 80 percent unique-correct and 5 percent wrong-only targets. Here
they are descriptive checks per source and age. The 576 cases in each
row reuse two centres, two correlated weightings and 144 overlapping
noise placements. They do not provide independent binomial trials or a
population test. Previous work inspected these simulations for the third
harmonic. This is a development exercise on a single geometry, without
an independent galaxy, external-field distribution or live cosmological
halo response.

[Summary](products/summary.csv) · [Thresholds](products/thresholds.csv) ·
[By noise corner](products/folds.csv) · [Trial decisions](products/decisions.csv)
