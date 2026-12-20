# Does the outer force difference survive the H I imaging test?

The [initial comparison](../rar_p2_sphere_1794964/) identified
WALLABY J125956−192430 after inspecting the predicted fields of
11 candidates. The [sensitivity study](../rar_p2_j125_1794969/)
showed that smoothing the H I profile changes the predicted
difference substantially. We then tested whether a fit to one side
of the H I map predicts the other side. We did not use measured
rotation velocities. These tests use different regions of the same
image and do not constitute independent galaxy detections.

## Image fits

The observations are the integrated H I map and the number of
selected channels per pixel. We use the original source mask and
outer r-band ellipse throughout. A nonnegative fit reconstructs a
radial profile at half-beam spacing. Each basis function passes
through projection and convolution with the restoring beam. The
penalty is the squared norm of the second differences after scaling
them by the smoothing strength divided by the median intensity
uncertainty. Stronger smoothing suppresses narrow features.

We split the image by the signs of its major and minor coordinates.
For each of the four fits, the training and test regions have a gap
of one beam FWHM across the dividing line. We scale the penalty
amplitude by the square root of the training pixel fraction. The
quoted score averages four rms errors, each in units of the estimated
pixel noise. A second score uses only the region within 3–5 beam
widths in deprojected radius. Those pixels cover approximately
7.5–8.7 beam areas on each test side. The estimates use thermal
noise and approximate beam weights. Masks, correlated channels and
asymmetry can affect both scores. The four partitions overlap.

## Force predictions

Each full-image model uses both stellar priors and the original
vertical structure and taper. We fixed the radius where the gas
taper starts at 64.50 arcsec to isolate the effect of smoothing.
The outer two ring centres are at 42.06 and 54.07 arcsec.
For these radii the minimum speed difference is the smallest
possible maximum absolute fractional error of the circular speeds
after adding a spherical halo with nonnegative, nonincreasing
density to the Newtonian baryons. The fit uses the same stellar
and gas masses as QUMOND. Zero means exact agreement at the
sampled radii within numerical tolerance.

[Grammar 1794973](../rar_p2_j125_cv_1794973/summary.csv) reproduced the
three earlier smoothing choices. Its smallest mean test error occurred
at the largest strength tested, 30. We extended the range to 1000 in
a second run. This extension followed inspection of the first results.
It checks the sensitivity of the forecast and cannot establish an
optimal smoothing parameter for real velocity data.

## Results from Grammar 1794979

We evaluated 17 strengths, five fits per strength and two stellar
mass estimates, giving 170 QUMOND fields. The solver used a periodic
256³ mesh with a side length of 32 beam widths. Both vertical scale
heights were 0.1 beam. The extended calculation reproduced the
earlier nine scores and pair results. Both mean prediction errors
reach their smallest sampled values at strength 100.

| Strength | Full fit rms | Mean test rms | Test rms at 3–5 beams | Rings 4–5 | Rings 3–5 | Rings 1–5 |
|---:|---:|---:|---:|---:|---:|---:|
| 1 | 1.249 | 1.416 | 1.433 | 10.18 / 13.40 | 10.18 / 13.40 | — / — |
| 30 | 1.284 | 1.364 | 1.298 | 0 / 0 | 0 / 0.19 | 20.02 / 7.01 |
| 60 | 1.298 | 1.354 | 1.272 | 0 / 0 | 0 / 0 | 6.03 / 0 |
| 100 | 1.308 | 1.353 | 1.265 | 0 / 0 | 0 / 0 | 4.76 / 0 |
| 150 | 1.319 | 1.358 | 1.272 | 0 / 0 | 0 / 0 | 5.46 / 0 |

The last three columns give minimum speed differences in percent
for the constant star formation rate and formed mass estimates,
respectively. A dash indicates an outward or zero acceleration at
one or more radii. At strength 1 the two inner accelerations point
outwards for both estimates. At 100 all five point inwards. The
fitted H I diameter at 1 solar mass per square parsec spans 11.87
beams at 100. The full map passes the mask and diameter checks at
all tested strengths except 1000. We use the same taper in each
case even when the fitted diameter changes.

[Download the figure](../rar_p2_j125_plot_1795003/smoothing.pdf)
or inspect the [scores by training side](../rar_p2_j125_plot_1795003/best.csv).

![Outer speed differences and errors in predicting the opposite half of the H I image](../rar_p2_j125_plot_1795003/smoothing.png)

The dotted line marks the minimum of the mean test error. The open
symbols at 1000 indicate insufficient H I support. The two curves
on the left overlap where both differences vanish. The right panel
shows errors in units of the estimated noise. The H I fit to all
pixels deteriorates as the opposite-side prediction improves up
to strength 100.

## What changes across the image?

The four training sides (major−, major+, minor−, minor+) favour
strengths 3, 100, 100 and 5 over all test pixels. In the outer band
the corresponding minima occur at 0.3, 200, 200 and 1. Two sides
therefore account for most of the mean improvement. This variation
limits the interpretation of the average. The force columns in
`best.csv` describe the full map at the strength selected by each
split. [Individual fits](pairs.csv) give a separate check. At fixed
strength 100 all eight half-map predictions admit exact matches at
the outer three radii. Over five radii the differences range from
0 to 3.96% for the constant star formation rate and vanish for the
formed mass estimate.

## Implication for sample selection

Keep J125956−192430 as an imaging sensitivity test. The apparent
outer discrepancy disappears for H I profiles that predict unseen
parts of this map at least as well on average as the original model.
The five-radius result depends on the stellar mass estimate and
includes a radius of only half a beam. The comparison lacks a
velocity projection through the beam, pressure support and a joint
fit of the stellar and gas geometries. We cannot claim a robust
discriminator from this candidate. A spherical fit at these radii
does not establish how frequently ΛCDM forms such a halo. We should
evaluate a common prescription for recovering H I structure on
independent maps before using observed rotation speeds.
