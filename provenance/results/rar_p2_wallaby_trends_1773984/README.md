# Does classification require curvature at the sampled radii?

Grammar 1773984 tested six WALLABY DR1 pilot galaxies with synthetic
velocities only. We used the six odd spectral weights per ring from the
[DR1 spectral experiment](../rar_p2_wallaby_shape_1773750). Each original
model supplies circular speeds at three or four ring centres. The control
fits an unweighted straight line to each draw at those radii before pressure
support, projection and beam convolution. Interpolation to zero at the
origin and extrapolation beyond the last ring still introduce structure.
Neither the gas brightness nor the pressure profile was flattened.

We perturbed the two endpoint speeds independently and interpolated linearly
between them. Half widths of 10 and 25 km/s are sensitivity tests. They are
not empirical uncertainty estimates. The discrete second differences at
the knots are invariant under these perturbations. After job 1773975
encountered negative circular speeds, we conditioned the common uniform
draws on positive speeds in all models and both controls at the widest
setting. This also conditions the narrower experiment. We rejected 379,
37 and 2 draws for J123636+063715, J124433-021916 and J124531-003203
respectively, and none for the other three galaxies. Each has 1536 accepted
draws split equally between library and evaluation.

The [audit](../rar_p2_trend_audit_1773994) reproduced all 12 unperturbed
counts and median log likelihood ratios from the previous cross-prior
experiment. The table gives balanced forced-choice accuracy for the two
input stellar prescriptions S and F. We mixed both stellar prescriptions
equally once per survey, using 768 mock surveys for each true model.
Rows share noise and draws. The first width describes the reference
library and the second describes the synthetic data.

| Widths (km/s) | Original S | Straight S | Original F | Straight F |
|---|---:|---:|---:|---:|
| 0 / 0 | 100% | 100% | 100% | 100% |
| 10 / 10 | 99.8% | 99.7% | 99.8% | 99.9% |
| 25 / 25 | 92.3% | 91.6% | 94.1% | 92.4% |
| 0 / 25 | 84.0% | 84.1% | 85.2% | 85.1% |

High accuracy persists without curvature at the sampled radii. A classifier
can exploit model-specific offsets and slopes despite finite perturbations.
These comparisons do not measure a unique contribution from curvature.
Each control uses its own reference library. They do not establish that
real galaxies favor either model. The largest unsupported flux fraction
where pressure correction gives negative squared streaming speed was
0.18% or less through 10 km/s. At 25 km/s it reached 9.66% in one draw
and the largest mean across draws was 0.405%. Treat that case as a stress
test. No observed velocity cube was opened.
