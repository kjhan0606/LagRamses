# DDO 168 middle ring prediction from two neighbouring rings

Grammar job 1756645 completed in 12 s. For each of the 256 and 512 grids,
the baryon plus prescribed NFW prediction has a smaller four-component
error in all 32 matched variants at 57 degrees and all 32 at 63 degrees.
QUMOND has the smaller error in all 32 at 69 degrees. Thus changing the
assumed inclination reverses the ordering at both resolutions. The data
do not establish a preference between gravity models in this test.

## Middle ring at 512 cells

Ranges in km/s cover 32 pairs per inclination. The gap is the distance
between the corrected predictions in four-dimensional velocity space.

| Inclination | QUMOND error | NFW error | Gap | Third harmonic error after correction, both models |
|---|---:|---:|---:|---:|
| 57° | 5.358–6.411 | 5.098–6.257 | 0.180–0.318 | 2.807–3.341 |
| 63° | 2.810–3.673 | 2.674–3.629 | 0.033–0.167 | 1.300–1.706 |
| 69° | 1.463–2.718 | 1.531–2.777 | 0.033–0.180 | 0.810–1.227 |

At 63 degrees the third harmonic errors before correction span 5.000–5.226
km/s. Direct interpolation alone reduces them to 1.553–1.965 km/s.
Much of this component is therefore predictable from the neighbouring
rings. The middle first cosine still exceeds both corrected predictions by
2.293–3.249 km/s. The third harmonic improvement alone cannot explain that
excess or establish its origin. An independent inclination constraint and
a model connecting the velocity components are needed.

## Conditional prediction

The input is the [odd harmonic decomposition](../ddo168_odd_1756615/README.md).
For each circular velocity template we add four line-of-sight terms with angular
basis cos(theta), sin(theta), cos(3 theta), sin(3 theta). Each amplitude is
affine in deprojected radius, including continuation over the neighbouring
beam support. This allows a smooth rotation correction as well as streaming.
These independent amplitudes do not impose a physical flow or gas continuity.

The measured response of the eight basis functions includes the template's
valid support, intensity weighting, beam and simultaneous order 0 through 3
ring extraction. Solving the eight endpoint equations at 1.24 and 2.89 kpc
exactly determines the correction. The middle coefficients at 2.06 kpc enter
only when evaluating prediction errors. The input masks, component selection,
pressure and intensity still use the full maps. This tests internal consistency
on a development galaxy. Endpoint noise propagates directly to the prediction.

In [bridge.csv](products/bridge.csv), raw denotes the original circular model,
linear adds a direct interpolation of measured endpoint residuals, and beam
uses the fitted intrinsic correction through the beam. Signed errors are
observed minus predicted in km/s. Third is the Euclidean norm of C3 and S3
errors. The largest absolute endpoint coefficient refers to a single intrinsic
line-of-sight term. In [comparison.csv](products/comparison.csv), joint uses
all four coefficients with equal weight in velocity units. The gap compares
the two corrected predictions. Counts describe correlated variants of the
same galaxy. They carry no likelihood interpretation.

The script checks the linear prediction operator against all eight basis
columns and compares the original ring and score tables byte for byte with
job 1756615. [Summary](summary.txt) · [Job script](job.sbatch)
