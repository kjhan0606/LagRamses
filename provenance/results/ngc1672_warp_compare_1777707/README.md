# NGC 1672 warped-source comparison

Grammar 1777684 reproduced all nine nominal measured-gas planar results
at 384³. Jobs 1777686 and 1777687 used a 768³ grid and a 192 kpc box
with a smooth tilted-ring amplitude of +0.35 and -0.35 degrees. The tilt
is zero at 120 and 184 arcsec, reaches its extremum at 152 arcsec, and
has zero radial slope at all three radii. The code deprojects the observed
stellar, atomic and molecular intensity maps onto the tilted midplane,
constructs three-dimensional densities, solves Newtonian and QUMOND
fields, and samples radial forces on the warped rings. The exponential
vertical profile is measured parallel to the reference vertical axis.
Both gravities use the same fixed-source geometry within each run.

Grammar 1777719 independently checked projection inversion, total and
column mass, an analytic force field, and zero-warp interpolation. A
prior overly strict per-cell tail test failed at 1.13e-14 because the
vertical deposition omits exponential tails beyond 30 scale heights.
The revised test bounds the tail explicitly and passed. The field code
itself is unchanged by the test correction.

Grammar 1777707 used one previously selected NFW halo with M200 =
1.3535e13 solar masses and c200 = 4.064, fixed across all radii and
both warp signs. Speeds are equivalent speeds from mean radial forces,
projected along the model major axis. They are not observed gas speeds.
For a flat QUMOND model and a +0.35-degree warped halo model, the halo
minus QUMOND projected speeds at 120, 152 and 184 arcsec are 0.966,
0.020 and 0.919 km/s. The unwarped differences are 0.933, -0.934 and
0.934 km/s. The illustrative warp closes the middle mismatch but leaves
both endpoint differences. Reversing the warp changes the outcome.

This is one halo witness and one prescribed warp, not an optimized bound
or a fit to a velocity cube. The earlier projection-only construction
allowed three independent inclination shifts and therefore had a different
geometry. Different halo parameters or warp profiles could yield a closer
match. Ring positions, beam smearing, pressure, streaming and dynamical
consistency of a warped disc require further study. Source and kinematic
uncertainties remain unresolved. The later analyst exposure to a public
kinematic summary is documented in
[the exposure record](../../NGC1672_KINEMATIC_EXPOSURE_2026-12-18.md).
