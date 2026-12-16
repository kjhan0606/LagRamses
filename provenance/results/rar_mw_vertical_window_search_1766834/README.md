# Blind Galactic aperture search for a vertical acceleration violation

Grammar 1766834 completed in 44 seconds with exit 0. All result
checksums passed. The calculation reproduces the earlier 13-model
Milky Way forecast at the original apertures to within 1e-10 in the
tabulated force units. It uses no measured velocities or accelerations.

We define 0.5 by 0.5 kpc rectangular windows in radius and positive
height with a 0.05 kpc padding on every side for the halo geometry.
The force averages use uniform volume weights in the nominal
windows. The tested axis ratio floors range from 0.20 to 1.00.
The outer profile family uses radii 9, 11 and 13 kpc and heights
0.5–1.5 kpc at 0.25 kpc intervals, within the published extent of
[Sylos Labini & Capuzzo-Dolcetta](https://doi.org/10.3847/1538-4357/ae7be7).
The local family uses a 0.5 kpc radial grid and heights 1.5, 2.0,
and 2.5 kpc. The complete padded local supports must fit within
3 kpc of the Sun at both reflected heights and within a common
azimuthal wedge of ±5 degrees. The geometry uses R_sun=8.122 kpc,
allows 0.05 kpc for the Solar vertical position and keeps the local
windows above 1 kpc. The footprint follows the published extent of
[Lim et al.](https://doi.org/10.1088/1475-7516/2025/01/021).
The geometry alone does not verify the actual extinction mask,
selection function, or velocity derivative support.

For each pair the worst contrast is the minimum difference in the
two QUMOND excesses when the same baryon model is subtracted.
For independent subtraction maximize the Newtonian contrast over
the baryonic family and subtract it from the smallest QUMOND total
contrast. The score divides each conditional difference by 2.4865
times the quadrature sum of the total force-per-height values. If
positive, the worst-case score gives the required equal independent
fractional measurement error for 80 percent Gaussian test power
at a one-sided size 0.05. Negative scores indicate overlap.

The force family comprises the original 13 models and one local
McKee-inspired model based on the tabulated midplane densities and
scale lengths and heights of Lim et al. Table 3 (arXiv:2305.13358v3).
The last model retains the independently adopted central Plummer
component for the global QUMOND solve. The additional family
provides a sensitivity to a different disc model, not a new prior.

| Footprint | Minimum halo axis ratio | Eligible pairs | Positive paired / independent contrasts, 14 models |
| --- | ---: | ---: | ---: |
| Outer | 0.2 | 4 | 0 / 0 |
| Outer | 0.3 | 13 | 2 / 0 |
| Outer | 0.4 to 1.0 | 18 | 5 / 0 |
| Local | 0.2 or 0.3 | 0 | 0 / 0 |
| Local | 0.4 | 4 | 0 / 0 |
| Local | 0.5 | 8 | 0 / 0 |
| Local | 0.6 | 12 | 0 / 0 |
| Local | 0.8 | 17 | 5 / 0 |
| Local | 1.0 | 20 | 7 / 1 |

For the outer profiles the best paired case is (R,z)=(11,0.5) and
(9,1.5) kpc, for a tested q floor of 0.4. Its worst positive
contrast is 0.33647 in units of 1e-11 m/s²/kpc, and the required
independent fractional precision is 2.42 percent. Every outer pair
has a nonpositive contrast for at least one independent baryon
subtraction. In the local volume one case at (9,1.5), (8,2.5) kpc
has a positive independently subtracted margin of 0.006079, or
about 0.050 percent required independent force precision. The
halo inequality for the full padded supports requires q>=0.97014.
The same local margin on the medium grid is 0.006077. The remaining
local positive case is evaluated at a higher angular and radial
resolution, wider isolated radial domain and with additional
local stellar/gas normalization sensitivity in the next test.
