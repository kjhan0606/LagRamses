# Prediction separation across the three registered IC 1954 rings

Grammar job 1766312 completed in two seconds with exit 0. The
two source prediction tables passed checksum verification.
We used all distinct available QUMOND, NFW and DC14 rows at the
fixed 40, 72 and 104 arcsec radii. No observed speeds or velocity
error bars enter the analysis. The 532 finite-model rows include
28 QUMOND and 252 rows for each halo family. The original
calculation varies the centre, deprojection, molecular conversion,
numerical grid or box size, and the registered halo parameters.
The tables do not span all combinations of these nuisance parameters.

A linear program finds the largest worst-case signed QUMOND-minus-halo
difference for a fixed three-ring contrast with unit L1 norm.
We compare the absolute speeds, project out a constant offset, and
project out both an offset and a slope in radius. The last case
has only one contrast dimension and reproduces the registered bend
up to normalization. The models are allowed to use different
archived variations, unless a centre and deprojection are fixed.

| Halo set across all archive variations | Absolute speeds | Remove constant | Remove constant and slope |
| --- | ---: | ---: | ---: |
| NFW | 2.791 km/s | 0.213 km/s | 0.160 km/s |
| DC14 | 0 | 0 | 0 |
| NFW and DC14 together | 0 | 0 | 0 |

Thus no common linear contrast has positive separation with both
halo families under the pooled geometry variations. The result
is limited to a linear decision and the finite available models.
If the centre and deprojection are fixed independently, the
slope-free score gives margins of 0.472 to 0.596 km/s across
the four archived geometry choices, each against both halo families.
For the same score, allowing each prediction to shift each ring
independently by at most epsilon closes the worst-case gap at
epsilon = 0.236 to 0.298 km/s because the weights have unit L1 norm.
This is a deterministic bounded-error budget. It is not a measured
statistical sensitivity, a line-of-sight error estimate, or a bound
on physical gas motions. The force-equivalent speed approximation,
geometry within each family, stellar mass variation, and pressure
support still need independent constraints. Keep the velocity data
masked and the registered rings fixed.
