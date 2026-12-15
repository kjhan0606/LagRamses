# Paired DDO 133 speed forecasts with deprojected baryons

The [three inclinations](../ddo133_tilt_1753736/README.md) sample
the reference orientation and two endpoints separated from the
reference by two degrees. At each sampled angle we multiply the
intrinsic speed by sin(i)/sin(38.9 degrees). The frozen control
uses the intrinsic curve at the reference angle throughout.
The reprojected comparison uses the field at each angle.
Both comparisons use the same discrete grid.

The fixed case uses 38.9 degrees. The shared case selects one
common inclination. The independent case allows a separate
inclination for each hypothesis. One choice must apply to all
six rings. We minimize the distance over all allowed assignments
per matched pair. The nine independent assignments include the
three shared assignments. We check the resulting distance ordering.

We use [the published marginal errors](../ddo133_errors_1753697/README.md)
and three hypothetical adjacent noise correlations. The
[summary](products/summary.csv) gives counts of pairs reaching
90 per cent optimal recovery for two fixed Gaussian alternatives
with equal prior probabilities. The continuous column gives the
[previous fixed field calculation](../ddo133_scale_1753716/README.md)
at the same spatial resolution. Gained and lost count changes
from the discrete frozen control to the reprojected calculation.
The [distances](products/distances.csv) retain the source and
halo offset for each pair. All distances are in whitened units.

The inclination grid gives only an upper bound on the minimum
separation over a continuous range. The calculation does not
model a warp or remeasure the velocities and covariance on the
shifted sky coordinates. The error profile remains fixed across
trial geometries. The three angles are sensitivity tests.

## Results of Grammar job 1753755

The [analysis revision](https://github.com/kjhan0606/LagRamses/tree/cb357a697ec2d66ed01a2e174433a2a5163b7afa)
uses the 125 pc mesh. Each entry counts pairs reaching 90 per
cent among 432 matched choices per halo family. The table assumes
independent errors across rings.

| Inclination | Frozen NFW | Reprojected NFW | Frozen DC14 | Reprojected DC14 |
| --- | ---: | ---: | ---: | ---: |
| Fixed | 233 | 233 | 432 | 432 |
| Shared | 229 | 213 | 432 | 431 |
| Independent | 3 | 22 | 318 | 342 |

Independent angles erode the ability to separate QUMOND from NFW
even after recomputing the fields. With independent angles and
adjacent error correlation 0.5 the reprojected counts are zero
for NFW and 288 for DC14. At correlation 0.9 the counts are four
and 274. H I coverage passed at all tested inclinations. A finer
spatial grid and intermediate angles are needed to quantify the
stability of individual threshold crossings.
