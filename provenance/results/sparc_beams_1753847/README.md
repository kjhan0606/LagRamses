# Angular separation available at fixed baryonic acceleration

Grammar job 1753847 ran [revision e5eebc0](https://github.com/kjhan0606/LagRamses/tree/e5eebc02b5e5a73aa818cd0cd4b362ca7d6c12a2).
It reproduced every field of the [earlier 0.03 dex inventory](../sparc_matched_1753798/products/inventory.csv)
for the 45 nearby galaxies outside the pilots. It read the same radii
and three baryonic contributions without using measured rotation speeds.

For each disjoint pair of triplets we took the smallest of five consecutive
radial gaps, including the gap separating the triplets. At fixed catalogue
inclination i the major-axis gap is the radial angle and the minor-axis
gap is that angle times cos(i). We imposed the spacing threshold before
ranking by the lower bound on the absolute baryonic contrast across
disc M/L from 0.3 to 0.7. The two projections bracket a flat disc with
circular rings. Actual beam shape, radial warps and velocity weighting
require a forward model.

The [21 qualifying pairs](products/pairs.csv) in five galaxies at 0.03 dex
include overlapping alternatives. The [common spacing sweep](products/summary.csv)
leaves six pairs in UGC 07524 alone at 10 arcsec along the minor axis.
Even the widest minimum minor-axis spacing reaches only 4.07 arcsec for
NGC 2903 and 6.15 arcsec for NGC 1003. The [source-specific table](products/selection.csv)
uses zero as a placeholder for both because their original response is
unverified. See the [source audit](../sparc_beam_inputs/README.md).

Neither KK98-251 nor UGC 00731 clears its respective 10 or 30 arcsec
threshold on the major axis. In UGC 07524 two alternatives nominally
clear 30 arcsec there. They share the same inner triplet and both
reach 30.026 arcsec, too close to the threshold to resolve with radii
quoted to 0.01 kpc. Both shrink to 20.86 arcsec on the minor axis.
The strongest surviving major-axis contrast has a floor of 0.00224 dex,
down from 0.01505 dex without the spacing cut. These are baryonic
contrast bounds. Neither measures separation between gravity models.

Retain UGC 07524 as an exploratory test of beam convolution and
side-dependent kinematics. No candidate yet warrants an assumption of
six independent velocities. [Full grid](products/inventory.csv) includes
tolerances of 0.01, 0.02 and 0.03 dex.
