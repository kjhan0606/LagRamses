# Can a displacement of the halo reproduce the signed force dipole?

In the static DDO 154 model with a single neighbour on the positive
x axis, the signed dipole is positive in QUMOND and negative in
Newtonian gravity with a centred spherical halo. This holds on all
12 rings in each of five meshes. The sign alone is fragile. A small
displacement of the halo towards the neighbour can change it. The
radial variation is harder to reproduce with a single displacement.

[Figure](offset.pdf) · [All rings](offset.csv) · [Fits](offset.json) ·
[Dipole definition](../iv_axis_1895342/README.md)

## What the numbers measure

At each radius we project the gradient of the potential onto the
companion direction with the angular weight defined by the real part
of the complex dipole. In Cartesian coordinates the statistic is the
azimuthal average of X cos(2θ) + Y sin(2θ), where X and Y are the
x and y derivatives of the potential. A constant acceleration makes
no contribution. The comparison subtracts the symmetric pair with the
same total companion mass. Its dipole vanishes by symmetry. The common
denominator is the mean inward QUMOND acceleration of the isolated
disc at that radius.

| Cell (pc) | Box (kpc) | Refinement parameter (kpc) | QUMOND at 7.64 kpc | Centred Newtonian at 7.64 kpc | Best single shift (pc) |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 250 | 256 | 8.5 | +2.092% | −0.0614% | 19.56 |
| 125 | 256 | 8.5 | +2.165% | −0.0608% | 20.18 |
| 250 | 256 | 10.5 | +2.092% | −0.0610% | 19.56 |
| 250 | 512 | 8.5 | +2.115% | −0.0614% | 19.78 |
| 62.5 | 256 | 8.5 | +2.170% | −0.0607% | 20.16 |

Grammar 1895410 reads the archived composite AMR solutions for
1792330, 1792331, 1792364, 1792365 and 1792490. The Newtonian dipole
agrees with that of the companion alone. Its difference from the
analytic isolated point mass with GM/d² = 0.003 a₀ at d = 32 kpc is
at most 2.24 per cent of that small signal. The calculation uses a
periodic box, a Gaussian companion and a discrete force. The figure
shows the finest curves, the ranges across meshes in the upper panel
and the other meshes in grey below. These variations are numerical
checks on one model. They do not estimate population scatter.

## Displaced halo control

We integrate the piecewise linear spherical density table from the
[fixed NFW experiment](../iv_live_1894544/README.md) and add the analytic
isolated halo force to the Newtonian disc and companion. A spherical halo
centred on the disc contributes zero to the statistic. We then move the
halo along the companion axis, leaving both the baryonic disc and the
ring centres fixed. We minimize the rms difference between the two
normalized dipole profiles, weighting all 12 radii equally over a search
from −800 to +800 pc. At the finest spacing the best displacement reduces
the rms difference from 1.185% to 1.028% of the reference force. Matching
the rings separately requires offsets ranging from 6.3 pc at 1.18 kpc
to 321 pc at 7.64 kpc. Offsets smaller than a cell are parameters of
the analytic halo model. The AMR calculation does not resolve such
motions of a live halo.

The experiment fixes the spherical profile, companion mass and direction.
It gives no constraint on a distorted or dynamically responding halo,
asymmetric gas, a changing centre or a dark halo around the companion.
The signed force coefficient is not directly observable as a velocity.
Testing its observational relevance requires live dynamics and a
projection onto the line of sight.
