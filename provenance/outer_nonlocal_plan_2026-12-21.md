# Why can the QUMOND excess increase across the disc?

[Earlier results](fire_ngc5105_bound_2026-12-21.md) showed a rise for
one disc in NGC 5105. Test whether the rise comes from averaging the
nonlinear function around the ring or from solving the three-dimensional
equation. This is an exploratory calculation on two previously studied
images. Neither pair met the acceleration matching criterion. Use no
observed velocities.

Use the H I orientation and the original distance. Compare 40 and 68
arcsec in NGC 5105, and 44 and 76 arcsec in NGC 4897. For each field
use (stellar M/L, relative gas mass) of (0.5, 1) and (0.3, 1.2). Keep
the 0.30 kpc exponential stellar scale height. Test gas scale heights
of 0.20 and 0.65 kpc. The latter is a sensitivity test. Keep the
original 256³ and 512³ boxes of side 128 kpc and the 384³ box of
side 192 kpc. Preserve the original brightness for the beam response.

At each radius compare the extra inward acceleration obtained by

1. applying ν−1 to the mean inward Newtonian field,
2. applying ν−1 to the magnitude of the full Newtonian vector at each
   midplane point and averaging the resulting radial components,
3. taking the difference of the full QUMOND and Newtonian solutions.

Report the change across the two radii in each case and the additive
contributions of azimuthal averaging and the field solve. Use the same
interpolation law in all three steps. The difference between steps 2
and 3 includes discretization errors. Check a second discretization
using normal fluxes at cell faces and the matching seven-point
Laplacian. Test the linear limit and an independent implementation
on a small periodic mesh. Also solve with ν(y) = 1/[1−exp(−√y)] at
the faces to test whether adopting the empirical RAR function as
the interpolation law changes the sign. This is a QUMOND source,
distinct from directly applying the empirical relation to the rings.

Compare predicted speeds after convolution with a constant extra
inward acceleration fitted to the inner speed alone. This is an example
of a spherical dark force, without a concentration or virial mass fit.
Use the existing NFW predictions only for the original nominal mass
and thickness. Check the original radial profiles independently.
Report sensitivities and failed cases without choosing new radii.
