# Spatial convergence of the response to moving five percent of the disc into a ring

The isolated solution in 1776186 uses a continuous azimuthal integral.
Changing the angular, radial and multipole orders together altered the
sampled speeds by at most 0.000047 km/s. The periodic AMR fixture in
1776183 uses 128 equally spaced Gaussian centres. We measure changes
relative to the smooth disc of 1775299 at each level. At each resolution
we hold the halo contribution V_Q,smooth^2 minus V_N,smooth^2 fixed
when adding the ring. We average the inward force over 128 angles.
The error includes both discretization and different outer boundaries.

| Method | Minimum change (km/s) | Maximum change (km/s) | Zero crossing (kpc) | Largest absolute model difference (km/s) |
|---|---:|---:|---:|---:|
| Isolated | -7.016 | 3.829 | 2.234 | 0.783 |
| L19 | -5.688 | 2.524 | 2.288 | 0.614 |
| L20 | -6.592 | 3.403 | 2.246 | 0.725 |
| L21 | -6.907 | 3.709 | 2.237 | 0.766 |

The first three quantities describe the QUMOND speed change. The minimum
and maximum occur at sampled radii 1.85 and 2.50 kpc in the isolated,
L20 and L21 calculations. The zero crossing uses linear interpolation.
At L21 the maximum absolute discrepancy in the QUMOND change is 0.1734
km/s. The discrepancy in the paired model difference is 0.0184 km/s.

At 1.77, 2.18 and 2.57 kpc we measure the central log acceleration
relative to linear interpolation in log radius and subtract the smooth
value. The isolated QUMOND and fixed halo responses differ by -0.000274
dex. L21 gives -0.000303 dex, about 11 percent larger in magnitude.
The agreement in individual speeds therefore overstates the precision
of this contrast. See 1776206 for the refitted halo. This experiment
uses a synthetic mass distribution and does not test how a live halo
responds to galaxy formation.
