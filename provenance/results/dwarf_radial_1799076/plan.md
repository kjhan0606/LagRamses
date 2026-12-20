# Does the radial change in acceleration depend on a velocity normalization?

The [DDO 154 pilot](ddo154_edge_2026-12-21.md) gave different rankings
for absolute speed and shape. Test the shape first in two further dwarfs
outside the original SPARC crossmatch. The project has already used these
maps. Published global kinematics were visible. Do not access observed
speeds, their errors or the velocity cubes. This is a feasibility test.
The [DDO 47 limitations](results/ddo47_inputs/README.md) and
[DDO 133 source choices](results/ddo133_maps_1753106/README.md) still apply.

Use the first and last third of the eligible published radii, rounding
the number of rings down. Omit the middle when computing the statistic.
For DDO 47 the groups are 120, 135 and 195, 210 arcsec. For DDO 133
use 66, 77, 88 and 143, 154, 165 arcsec. For each group take the mean of
log10(V²/R). Define S as outer minus inner, in dex. A constant multiple
of V cancels. Also show the endpoint contrast and the full circular
speed profiles. Neighbouring rings in a group need not be independent.
Check the gap between groups against twice the deprojected beam width.
In DDO 47 use the actual common 18 arcsec image. At 55 degrees the
60 arcsec gap fails. Include that case as a stress test only. In
DDO 133 use the conservative 24.62 arcsec width in the disc plane.
This check does not predict the effects of the beam on the velocities.

For each archived baryon distribution use its own Newtonian and full
QUMOND solutions. Transfer only the dark matter from FIRE-2 Core m11b
to both galaxies. Include m11q for DDO 47 to bracket the nominal
stellar mass. With V-band M/L = 1 the DDO 47 model has 1.36 × 10⁸
solar masses, between the catalogue values of 4.5 × 10⁷ and 3.7 × 10⁸.
DDO 133 is close to m11b at the reference 3.6 μm M/L of 0.5. Report
actual mass offsets at every setting. None of these transfers describes
a halo that has responded to the new baryons.

Compute the exact spherical enclosed force and the mean inward
acceleration in the neutral gas plane out to 20 kpc in the two donors.
Hold the halo mass and radii fixed. Use Plummer smoothing at 104 pc
and test 52 and 208 pc. Repeat the m11b reference with particles to
114 kpc. Verify the DDO 154 reference forces. Compare the paired
values of S, then compare the full ranges, allowing different disc
assumptions in the competing fits. Include the limiting case of a
free nonnegative dark normalization by taking its extrema analytically
or bounding them. State separately what is true of a transferred halo
and what holds for any halo with a nonincreasing acceleration. Do not
infer a detection from these static fields.
