# Inclination sensitivity of the NGC 1672 three-radius contrast

Grammar 1777480 used the 75 continuous-halo predictions from 1777358.
The PHANGS reference inclination of 42.6 degrees is recorded with its
source in [the image-input register](../mhongoose_dr3_screen_inputs/README.md).
The calculation evaluates the exact trigonometric expression and checks
it in both directions. No kinematic measurement was a numerical input.
See the [analyst exposure record](../../NGC1672_KINEMATIC_EXPOSURE_2026-12-18.md).

For circular rotation on the major axis, V_los = V_c sin(i). Consider
an illustrative geometry error in which only the middle radius has a
true inclination different from the common adopted inclination i0. The
shift in the middle-minus-endpoints log-acceleration contrast is
2 log10[sin(i_mid)/sin(i0)]. At 768³ in a 192 kpc box, a middle-ring
inclination change of about 0.295–0.298 degrees in absolute value gives
0.004881 dex, the smallest certified QUMOND–NFW contrast gap across the
five matched gas prescriptions. For the measured gas case the analogous
change is 0.338–0.342 degrees for the conservative 0.005608 dex gap.
The exact bounds and other grids are in summary.json.

A single inclination error common to all radii gives a common
multiplicative speed error and cancels exactly in this contrast, if the
radii and other model quantities remain fixed. The calculation is a
sensitivity illustration: the true radial inclination uncertainty and
its covariance have not been measured here. A real warp also changes the
positions sampled in the disc and the inferred surface-density maps, and
noncircular motions violate the assumed relation. Model force fields would
need to be recomputed for a joint uncertainty analysis. The assumed NFW
range, matched gas maps, boundary conditions and finite mesh also limit
interpretation. The result is not an estimate of an observed warp or a
detection threshold.
