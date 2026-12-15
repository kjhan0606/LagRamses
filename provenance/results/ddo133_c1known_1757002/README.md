# DDO 133 local and full first-harmonic discrimination

Grammar 1757002 at 16a98817. Mean within-fold ROC area is higher with
the full C1 curve for all six comparisons. When the four-zone halo
and age are known at 85 Myr, the bend classifier assigns 410 of 576
QUMOND and 431 of 576 halo inputs correctly. Full C1 gives 537 and
543 respectively. Overall normalization and smooth radial variation
therefore carry useful information in this constructed example.
These directions can also absorb geometry and mass uncertainties.
The performance of the full curve cannot be attributed to local
structure alone.

| Age (Myr) | Alternative | Bend ROC area | Full ROC area |
|---|---|---:|---:|
| 35 | Spherical | 0.721 | 0.994 |
| 35 | One zone | 0.761 | 0.991 |
| 35 | Four zones | 0.723 | 0.937 |
| 85 | Spherical | 0.926 | 1.000 |
| 85 | One zone | 0.817 | 1.000 |
| 85 | Four zones | 0.795 | 0.983 |

Even the best local comparison leaves 80 of 576 QUMOND and 73 of
576 spherical injections misclassified in a forced decision. The
comparison is conditional on known simulation settings. There is no
new empirical gravity test or physical halo prior. Preserve the
withheld velocity profile.

## Scope and method

Use the [same synthetic fits](../ddo133_quadnoise_1754679/README.md)
as the [unknown-age recovery](../ddo133_c1mock_1756991/README.md).
Grant knowledge of the source age, centre, weighting and the particular
halo alternative. Within each such condition, train a linear discriminant
on all 108 placements in three off-source noise corners for each class.
Hold out the fourth corner for scoring. Both classes in a pair share
the same noise locations. Repeat for all four held-out corners.
The classifier learns the mean vectors and a shared covariance, with
10 percent diagonal shrinkage, separately for each condition. It assigns
the nearer mean in this metric with equal prior weights.

Full uses six values of twice the logarithm of C1. Bend uses the four
overlapping second differences scaled by −1/2. This removes a constant
and a linear radial trend in log speed. Full retains those directions.
These tests force a decision. Their accuracies are distinct from
unique decisions when ambiguous answers are permitted. The mean ROC
area averages the 16 within-fold ranking scores for a given age and
halo type. A score of 0.5 corresponds to chance ranking. Placements,
centres and weightings reuse data. This is a conditional diagnostic
on one development galaxy, without independent trial uncertainties.

For planning only, the equal-covariance Gaussian separation for 80 percent
power at 5 percent false positives on a one-sided test is
Phi_inverse(0.95) + Phi_inverse(0.80). The relative_noise column divides
the median training separation by this sum. It assumes the entire noise
standard deviation can be rescaled uniformly and the true means are
known. Training separation can be optimistic. These ratios cannot
establish an observing time or an actual detection threshold.

[All folds](products/folds.csv) · [Summary](products/summary.csv)
