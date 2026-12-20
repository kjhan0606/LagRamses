# What determines the predicted speed difference in J125956−192430?

Job 1794969 used the [existing conditional mass estimates](../rar_p2_dr2h_sps_1773341/)
and [seven H I profiles](../rar_p2_dr2h_hi_1773203/). It solved the
three-dimensional Newtonian and QUMOND field equations for each
profile, two stellar mass estimates and five choices of disc structure.
It reproduced the four earlier coarse-grid configurations at nominal
gas smoothing. The 256³ periodic grid covers 32 beam widths. The seven
gas curves share the source mask. The original and nominal flux scales
are identical here. The 70 cases do not represent independent galaxies
or draws from an uncertainty distribution.

The reference model uses scale heights of 0.1 beam and tapers the gas
over one beam beyond 64.50 arcsec. A second model doubles both heights
and both taper lengths. A third extends the gas to nine beams before
tapering. A fourth interpolates cumulative stellar mass in area with
a shape-preserving cubic and eight subannuli per original bin. Each
annulus has its original mass. We leave the final annulus unchanged.
The last model combines extended gas and stellar interpolation.
We vary only the gas fit when using alternative optical geometries
for H I. A fully joint refit of stars and gas remains open.

At 42.06 and 54.07 arcsec all 70 predictions require a rise in
(g_Q − g_bar)/R. The [spherical test](../rar_p2_sphere_1794964/)
forbids such a rise for a nonincreasing halo density. The minimum
fractional speed differences over the pair span 3.02–35.80%.
[Strong smoothing](summary.csv) gives 3.02–6.42% and weak smoothing
gives 20.77–35.80%. The nominal H I fit gives 9.14–15.10%.
A separate issue arises at 6.01 and 18.02 arcsec. The QUMOND
acceleration points outwards in every case. No circular speed is
assigned there. This makes the gas geometry and radial support
particularly important.

The [pair statistic](sensitivity.csv) uses angular radii in beam
units. Multiplication by the positive physical length per beam
converts a physical g/R into the tabulated g per beam. The sign of
a difference is independent of that factor. All fits use the same
baryons in the two models. The measurements describe intrinsic
predictions with no observed velocity, beam response of a velocity
field, pressure support, external field or noncircular motion.
