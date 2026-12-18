# A common linear shape statistic for NGC 2403

Grammar 1775423 reproduces all 270 archived scenario distances at each
spacing. The rows shared with 1775383 match exactly. The two models use
the archived FR02 source and SPARC ring coordinates. The comparison
adds a photometrically assigned spherical NFW halo to the Newtonian
disc. It does not use a cosmological hydro prediction.

We project log acceleration onto the existing unit-noise shape
coordinates. They remove a power law over the whole curve or separate
power laws in each radial interval. For each error model and interval
choice, x_i denotes QUMOND minus NFW in these coordinates for scenario
i. We seek one unit vector u maximizing the smallest u dot x_i.
Every convex average of the x_i has norm at least as large as this
optimum. We minimize that norm and check the smallest projection onto
the resulting unit direction. These feasible upper and lower bounds
agree within 0.0001. A large distance in one scenario need not survive
the requirement of a common direction.

| Treatment of stellar M/L | Whole curve | 2 kpc intervals | 4 kpc intervals |
|---|---:|---:|---:|
| Shared | 1.775–2.132 | 0.222–0.387 | 0.471–0.604 |
| Independent | 1.360–1.712 | 0.216–0.330 | 0.337–0.504 |

Each range spans three assumed error correlations and, for local tests,
two bin origins. Each choice has its own optimized weights. Values are
in units of assumed statistical error. They do not measure observed
preference or detection significance. The scenarios span two discrete
M/L choices (0.5 and 0.7), nine halo assignments and two spacings
(125 and 62.5 pc). They do not cover all plausible systematics.

In bounds.tsv, matched uses the same M/L and spacing within each pair.
Independent_ml allows separate M/L choices but pairs the same spacing.
Fine uses only 62.5 pc. Crossed allows different spacings at common M/L.
The last two columns always describe the matched grid change across
18 parameter combinations. They report the maximum norm of the change
in the signed difference vector and the maximum ratio to its fine-grid
norm. These are sensitivity checks, not absolute discretization errors.
The largest relative shift is below 5% globally and reaches 26.1% locally.
The weights act on ring log10 accelerations in the original order.
No noisy observation was projected to claim a detection.

Run `sha256sum -c artifacts.sha256` here. The full source and input
hashes apply in /gpfs/kjhan/RAR_QUMOND/analysis/ngc2403_common_shape_1775423.
