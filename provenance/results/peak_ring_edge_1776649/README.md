# Does subtracting the smooth disc remove the AMR boundary effect?

Grammar 1776649 used the 19-variable build 1776581 with the optional
eighth-degree smoother and GMRES restart length 40. All twelve fixed
epoch solves reached both residual targets on one MPI rank. The fixture
redistributes five percent of a Gaussian disc into a ring at 2.18 kpc.
The restricted grid ends the finest refinement at |x| = 2.265 kpc.
The outer sample at 2.57 kpc crosses this boundary. Each layout matches
a fixed halo to its smooth disc before computing the ring response.

The statistic compares the QUMOND and halo changes in log acceleration
at 2.18 kpc relative to log-radius interpolation from 1.77 and 2.57 kpc.
The isolated reference gives -0.000273958 dex. The last column measures
the largest absolute change in the azimuthal mean model gap at those
three radii when the grid boundary moves.

| Level | Wide (dex) | Restricted (dex) | Shift / absolute reference | Max shift (km/s) |
|---|---:|---:|---:|---:|
| 19 | -0.00042017 | -0.00023686 | 66.91% | 0.0574 |
| 20 | -0.00035951 | -0.00023028 | 47.17% | 0.0334 |
| 21 | -0.00030330 | -0.00027306 | 11.04% | 0.0093 |

At L21 a single direction changes by up to 0.250 km/s in the QUMOND
ring response. The shift mixes grid resolution with the interface effect.
The small error of the restricted L21 result relative to isolation
can include cancellation. The test uses a synthetic source at z = 0.
It does not validate a cosmological run or an observed galaxy.
