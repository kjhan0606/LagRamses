# Sensitivity to the innermost radius of NGC 2403

Grammar 1778864 independently reproduced the full-curve distances and
squared shape residuals from [1778862](../ngc2403_algebraic_shape_1778862/)
by generalized least squares. At each cut we rebuild the covariance for
the remaining rings and remove an offset and slope in log radius. Adding
an arbitrary affine function of log radius leaves the distance unchanged.

The table uses the 62.5 pc grid. D spans the three covariance choices.
The last two columns use independent ring errors. Q denotes the 3D field,
A the radial algebraic prescription. The maximum speed gap is unsigned.

| M/L | Minimum radius (kpc) | Rings | Max gap (km/s) | D | χ² Q | χ² A |
|---|---:|---:|---:|---:|---:|---:|
| 0.5 | All | 64 | 4.94 | 3.00–3.74 | 707.58 | 622.58 |
| 0.5 | 2 | 54 | 4.40 | 2.91–3.50 | 667.55 | 582.08 |
| 0.5 | 4 | 34 | 3.32 | 2.56–2.75 | 157.40 | 153.87 |
| 0.7 | All | 64 | 4.80 | 2.02–2.38 | 601.45 | 566.05 |
| 0.7 | 2 | 54 | 3.98 | 1.97–2.26 | 493.16 | 465.25 |
| 0.7 | 4 | 34 | 2.80 | 1.83–1.98 | 106.89 | 109.84 |

The models still differ outside 4 kpc. Their residual ordering reverses
for M/L 0.7. Both residuals exceed the 32 independent shape coordinates
by a large factor. These post hoc cuts on one pilot galaxy cannot select
the preferred theory. Specify the radial eligibility rule from resolution
and source coverage before opening independent kinematic data.
