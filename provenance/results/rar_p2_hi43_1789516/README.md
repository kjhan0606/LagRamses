# H I geometry as a guide to optical follow-up

Grammar 1789516 (009f71b5) used all 43 quality-zero objects above the
preliminary six-beam span cut in the 55-object high-resolution frame.
The inputs are the moment-zero maps, channel counts, catalogue noise
and fluxes, and prior imaging results. The job read no rotation speeds,
velocity maps or spectra. The seven variants reuse the positive radial
profile fit, beam convolution and crossing coverage rule from 1773203.

We centre the default ellipse on the positive flux centroid. We subtract
the Gaussian beam covariance from the second moments and infer inclination
for a thin disc. The other three geometries omit beam subtraction, weight
the detection footprint uniformly, or fix the centre at the catalogue
position. We also vary the smoothing penalty and flux calibration at the
default geometry. A rotated elliptical Gaussian checks the PA convention
and beam subtraction. Mask truncation, non-axisymmetry and warps can
bias these moments.

On 23 objects with DR10 optical estimates the median absolute differences
are 8.41 degrees in inclination, 15.72 degrees in position angle and 0.531
beam in centre position. Among the 20 with both sets of H I fits, four
pass the six-beam supported diameter test with either geometry and 11 fail
with either. Three pass only with the gas geometry and two pass only with
the optical geometry. These are comparisons of H I support, excluding the
separate optical quality cuts. The optical measurements are provisional.

Of the 17 centres outside DR10, four have at least five whole radial beam
widths under all seven gas fits and estimated inclinations in 35–75 degrees
under all four gas geometries.

| WALLABY | Minimum diameter in beams | Whole radial beam widths |
|---|---:|---:|
| J100550−441338 | 20.58 | 10 |
| J100916−431959 | 17.57 | 8 |
| J130213−145817 | 19.98 | 9 |
| J132019−123420 | 32.30 | 16 |

The counts describe geometric extent. They do not count independent
velocity measurements or require full optical coverage of those rings.
All 17 positions advance to the same optical check, including sites
with incomplete gas support. The DR10 selection criteria are unchanged.
The full input and output manifests passed on Grammar. Check artifacts.sha256
for the compact results here.
