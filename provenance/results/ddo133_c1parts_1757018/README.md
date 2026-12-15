# DDO 133 hidden-age C1 decomposition

Grammar 1757018 reproduced all 4,608 local decisions and distances
from 1756991 (distance tolerance 1e-9). The full curve improves
within-condition ranking in all six comparisons over the bend vector.
The largest risk is a false QUMOND decision when the fitted library
does not include the input halo shape.

| Score | Mean ROC area range | Source and age cells passing out of eight |
|---|---:|---:|
| Bend | 0.561–0.845 | 0 |
| Shape | 0.774–0.916 | 0 |
| Full | 0.865–0.999 | 1 |
| Trend | 0.820–0.999 | 1 |
| Level | 0.575–0.999 | 1 |
| Slope | 0.563–0.938 | 0 |

At 85 Myr the full curve accepts QUMOND alone for 550 of 576 QUMOND
injections. For the withheld four-zone halo at that same age it also
accepts QUMOND alone for 358 of 576 injections. Only six uniquely select
a halo, 175 accept both and 37 reject both. The corresponding mean ROC
area is 0.961. A high conditional ranking score coexists with poor
classification because the threshold rule uses two absolute distances
and because the score distribution can shift between conditions.
No score passes in both directions across the test set.

## Matched comparison

The input is the [DDO 133 simulated spectral recovery](../ddo133_quadnoise_1754679/README.md).
The [local test](../ddo133_c1mock_1756991/README.md) fixes the template
ages, calibration and withheld noise corners. These choices remain fixed.
Unlike the [known-condition diagnostic](../ddo133_c1known_1757002/README.md),
the classifier searches both centres and all twelve template ages and
has no four-zone halo templates. The classification rules also differ
between those experiments, so a change in performance across experiments
cannot be attributed solely to knowing the age.

At six equally spaced positions use twice log10 C1. Level is its mean,
slope is the least-squares linear coefficient per ring step, and bend
is the vector of four overlapping middle-minus-endpoint-mean contrasts.
Trend combines level and slope. Shape combines slope and bend. Full
includes all six components. These are an invertible change of basis.
A common speed multiplier leaves shape unchanged. This operation does
not capture the spatial remapping caused by changing inclination.

For each weighting and excluded noise corner, estimate the full covariance
in this basis with ten percent diagonal shrinkage and restrict it to each
subset. The test checks that adding components cannot decrease the
minimum distance to either template family. Family acceptance radii are
recalibrated for dimension using the same order statistic. The proposed
targets here mean at least 461 correct-only and at most 28 wrong-only
out of 576 placements per input and age.

ROC area ranks the difference of the nearest halo and QUMOND distances
within each centre, noise corner, age and weighting. Report the mean of
the 16 areas per halo input and age. The ranking uses no acceptance
threshold. A high area alone cannot guarantee a single usable threshold
when the true centre and age are unknown. All results are correlated
reuses of a single synthetic experiment. The mean radial forces are
matched by construction, with no independent galaxy or live halo.

[Summary](products/summary.csv) · [Counts by fold](products/folds.csv) ·
[ROC areas](products/roc.csv) · [Radii](products/thresholds.csv)
