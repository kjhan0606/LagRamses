# Does the H I reconstruction transfer between WALLABY galaxies?

We set aside [J125956−192430](../rar_p2_j125_cv_1794979/README.md).
Its integrated intensity suggested exploring much stronger smoothing
than in the original radial fits. We use it only to reproduce the
previous image scores. The other nine galaxies in the
[ring inventory](../rar_p2_ring_inventory_1778409/rings.csv) already
have imaging forecasts. This is a check on transferring a method
between maps. It does not constitute a new blind discovery sample.
We did not use observed rotation speeds.

## Method

For each map we fitted an axisymmetric nonnegative H I profile to
one side and predicted the other. The split followed each projected
axis in both directions. We excluded a central strip one beam wide
between the two sides. We convolved the model with the beam and
scaled residuals by estimated thermal noise using the number of
selected channels. The curvature penalty scales with the square
root of the fitted pixel fraction. The 17 strengths range from
0.3 to 1000. Each map contributes the mean of four rms values.
The splits overlap. The mask, geometry, flux correction and noise
normalization are common to both sides. Neither pixels nor folds
are independent trials.

For each target we minimized the mean score across all *other*
galaxies with flag 0. This uses six training galaxies for each
flag-0 target and seven for the two flag-4 checks. Each training
galaxy has equal weight. We tested the choice on the excluded map,
then used the whole map to estimate accelerations. We also evaluated
strengths 1 and 100. If the H I diameter at 1 M☉ pc⁻² no longer
covers every complete annulus, or the crossing lacks mask coverage,
we flag the prediction and do not use it as evidence for separation.

The field solver uses a periodic 256³ mesh spanning 32 beam widths,
with stellar and gas scale heights of 0.1 beam. For each galaxy
we fix the original taper radius, optical geometry and stellar
profiles. The nominal accelerations must reproduce the old values.
For each stellar mass prior we solve the three-dimensional QUMOND
equation and use [the spherical mass constraints](../rar_p2_sphere_1794964/README.md)
to minimize the largest absolute fractional error in circular speed.
Each fit uses the same baryonic map in both models. A second fit
excludes the innermost ring at half a beam. We require an inward
QUMOND acceleration throughout each fitted set. Linear programming
checks the constraints independently.

## Results from Grammar 1795190

[Opposite-side errors](scores.csv) selected strengths 3, 5 or 7 when
we withheld one flag-0 galaxy. All seven maps passed the coverage
check at the selected strength. The original strength was 1. The
pilot's preferred strength of 100 increased the error on every one
of the nine other maps. J103523−281855 also lost support at 100.

| Galaxy | Flag | Rings | Selected strength | Error at 1 | Error at selection | Error at 100 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| J103523−281855 | 0 | 3 | 5 | 2.092 | 2.054 | 3.232 |
| J104016−274630 | 0 | 3 | 7 | 1.901 | 2.023 | 4.616 |
| J123636+063715 | 0 | 3 | 5 | 2.156 | 2.154 | 3.669 |
| J124350−003344 | 0 | 4 | 5 | 3.005 | 2.977 | 4.847 |
| J124433−021916 | 0 | 3 | 5 | 3.277 | 3.278 | 5.916 |
| J124531−003203 | 0 | 3 | 3 | 3.152 | 3.072 | 3.989 |
| J130235−113803 | 0 | 6 | 5 | 1.276 | 1.276 | 1.369 |
| J100342−270137 | 4 | 6 | 5 | 1.944 | 2.003 | 2.322 |
| J100426−282638 | 4 | 5 | 5 | 1.607 | 1.625 | 3.231 |

The difference from strength 1 is small and changes sign. The
[full results](summary.csv) show that four of the seven errors
decreased. For J130235−113803 the score rose from 1.27566 to
1.27594. For one stellar prior its minimum speed difference fell
from 2.35% to zero. A change that barely affects prediction of the
image therefore changes the apparent ability to distinguish gravity
models for this galaxy.

At the transferred strength all 14 combinations of flag-0 galaxy and
stellar prior admit an exact spherical match within numerical tolerance
at the sampled radii. The conclusion holds after excluding the first
ring. J100342−270137 with flag 4 has a residual of 0.27% for one
prior and zero for the other. J100426−282638 gives zero for both.

The [fits](limits.csv) allow different spherical profiles for different
maps. Densities must be nonnegative and nonincreasing. They need not
follow an NFW profile. This result places no prior on how frequently
ΛCDM forms a suitable halo. It concerns circular speeds before beam
convolution, pressure support and noncircular motions. A comparison
with a physical population of simulated haloes remains necessary.
