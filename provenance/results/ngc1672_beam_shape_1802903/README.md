# Rotation curve shape in NGC 1672 outside the bar

For the three previously selected major-axis radii define C = V(152) − [V(120) + V(184)]/2, with radii in arcseconds. Each V is half the velocity difference across the galaxy after weighting by positive H I intensity and the restoring beam. C removes any constant or linear radial velocity trend. The narrower triplets in shape.json share apertures and are correlated. None of the calculations reads observed velocities.

| Force cell width | Disc used for both models | QUMOND C (km/s) | Interval enclosing QUMOND C minus NFW C (km/s) |
| --- | --- | ---: | ---: |
| 250 pc | Flat | 5.145 | 1.336 to 1.897 |
| 250 pc | Warped | 6.590 | 1.370 to 1.638 |
| 375 pc | Flat | 4.916 | 1.238 to 1.770 |
| 375 pc | Warped | 6.371 | 1.262 to 1.532 |

Interval endpoints are rounded outward. Each row holds the baryon map and disc geometry fixed while varying one NFW halo over the previously adopted mass and concentration range. All earlier five-aperture predictions in the [matched-disc forecast](../ngc1672_common_disc_1802177_1802178/) reproduce exactly before adding the new bounds. These are deterministic intervals for the specified source, beam model and halo family. The circular model omits pressure support and streaming. The molecular distribution outside the mapped area is uncertain.

If the disc geometry can differ between fits, a warped NFW disc can reproduce the flat QUMOND value of C on either grid. In the warped NFW calculation the sampled extrema bracket 5.14452 on the fine grid (4.99022 to 5.17695) and 4.91572 on the coarse grid (4.87710 to 5.06562). The interpolation in halo parameters follows from continuity on the connected allowed domain. Matching C does not imply equality of the five speeds. The prescribed warp peaks at 0.6175 degrees. An independent constraint on inclination as a function of radius is therefore important for this test.

## Numerical enclosure

We partition log halo mass and the offset from the mass–concentration relation into 1,024 intervals each. At each radial knot within the virial radius the circular speed rises with either parameter. For the NFW enclosed mass write A(x) = d ln f(x)/d ln x, where f(x) = ln(1+x) − x/(1+x). A decreases from 2 to 0. If u = c R/R200, the derivative with respect to log concentration is A(u) − A(c) ≥ 0. Along the adopted concentration relation the mass derivative is 1 − A(u)/3 + (d ln c/d ln M)[A(u) − A(c)] ≥ 1/3 − 0.22 > 0. The baryonic contribution is fixed. Opposite parameter corners therefore enclose the native speed at each knot. We apply the signed linear weights for C after combining the beam responses. Positive and negative weights use opposite endpoints. The extrema at sampled vertices lie inside the resulting bounds. The parameters that give an extremum can differ among triplets.

Jobs 1802903, 1802914 and 1802916 ran on Grammar. The last two subdirectories include the full profiles and source manifests. The original inputs remain in their recorded run directories. NGC 1672 remains exploratory under the project’s [kinematic exposure record](../../NGC1672_KINEMATIC_EXPOSURE_2026-12-18.md).
