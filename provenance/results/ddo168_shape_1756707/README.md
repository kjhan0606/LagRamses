# DDO 168 photometric orientation

Grammar 1756707 completed in 9 seconds. All 192 fits returned finite
axis ratios and angles. With a 120 arcsec semimajor axis, IRAC gives
151.3–151.9 degrees and both H I reductions together give 150.0–151.9
degrees. At 320 arcsec the H I position angles fall to 133.9–135.5 degrees.
These are cumulative measurements, so the change does not measure a local
warp amplitude.

[Johnson et al. (2015), Tables 1 and 2](https://arxiv.org/pdf/1504.06673)
give a morphological axis of 153 degrees and a kinematic one of 275.5 degrees
(equivalent to 95.5 degrees). The latter defines the axes of the existing
[middle-ring comparison](../ddo168_bridge_1756645/README.md). The large
difference in orientation prevents using the inner light as a circular
tracer in that same plane without a model of intrinsic shape.

| Tracer | Aperture (arcsec) | Apparent q | Thin inclination (deg) | q0 = 0.20 (deg) |
|---|---:|---:|---:|---:|
| IRAC | 120 | 0.411–0.424 | 64.9–65.8 | 67.5–68.5 |
| H I | 120 | 0.438–0.468 | 62.1–64.0 | 64.4–66.6 |
| H I | 200 | 0.431–0.454 | 63.0–64.5 | 65.4–67.0 |
| H I | 320 | 0.557–0.573 | 55.0–56.2 | 56.8–58.0 |

Do not select a winning gravity model by fixing inclination from these
moments. Test position angle and inclination together with streaming.

## Method and limitations

The analysis reads IRAC channel 1 and two integrated H I images with the
[photometric centres](../ddo168_light_1755630/README.md). It does not read
velocities. Each aperture has fixed semimajor axis a in arcsec. We iterate
signed second moments about a fixed centre, multiplying intensity by
max(0, 1 - m²/a²) at elliptical radius m. The square root of the eigenvalue
ratio and the major eigenvector set the next ellipse. Position angle is east
of north modulo 180 degrees. Round and flattened initial ellipses test
convergence. A failed fit returns NaN. Two rotated Gaussian images test
the axial ratio and angle conventions.

The IRAC variants use 7 or 15 pixel median filters and constant backgrounds
from 130–145 or 145–180 arcsec. The H I variants use natural or robust
weighting and circular beams of 13.5 or 18 arcsec. The moments retain
instrumental smoothing. Apertures overlap and emphasize the inner galaxy.

For an axisymmetric oblate tracer of intrinsic axial ratio q0,
cos²(i) = (q² - q0²)/(1 - q0²). The thin, mid and thick columns assume
q0 = 0, 0.20 and 0.35. These are sensitivity choices. A measured q below
q0 has no such solution. Intrinsic elongation, substructure and changing
orientation can all break this inference. The ranges are descriptive.

[All fits](products/shapes.csv) · [Ranges](summary.txt) · [Inputs](parents.sha256)
