# Isolated QUMOND reference for an oblate Gaussian disc

Grammar 1776173 compares the periodic AMR speeds in 1775299 with an
isolated axisymmetric solution. The density has dispersion 1.133 kpc
in the plane, axis ratio 0.25 and mass 9.27517e9 solar masses.
The fixture has zero external field. The two calculations share
the interpolation function and the rounded Mpc conversion.

The reference integrates the Newtonian gradient of a Gaussian over
similar ellipsoids. It multiplies the gradient by nu and expands the
resulting flux in radial and tangential vector spherical harmonics.
Integration by parts moves the divergence onto the radial Green
function. The equatorial gradient contains the local radial flux
and integrals over smaller and larger radii for even l from 2 to 128.
The monopole contributes only through the local term. The exterior
integral uses x = R/r. The calculation requires no potential at infinity.

We checked the spherical limit, recovered the Newtonian field with
nu = 1 and matched the separate Newtonian reference in the AMR table.
Raising the maximum degree from 64 to 128 changes speeds by at most
1.06e-8 fractionally. Raising quadrature order from 144 to 192 at fixed
degree changes them by less than 6e-13. These differences measure
numerical sensitivity of the reference. The earlier attempt 1776167
failed to parse a blank column. Job 1776170 used explicit tab separators
and checked degrees 32 and 64.

| Radius (kpc) | Isolated QUMOND (km/s) | L21 (km/s) | L21 offset |
|---:|---:|---:|---:|
| 1.77 | 152.736 | 152.708 | -0.0180% |
| 2.18 | 159.819 | 159.849 | +0.0185% |
| 2.57 | 159.859 | 159.933 | +0.0463% |

At these radii subtract the line through the two endpoints in log
acceleration versus log radius from the central log acceleration.
The isolated result is 0.0172581 dex. L21 differs by +0.00000557 dex.
The offsets at L19 and L20 do not decrease monotonically. The
algebraic prescription differs by -0.0002122 dex. At 0.6 kpc the
algebraic speed is 76.52 km/s and the field solution gives 73.34 km/s.

Differences include boundary conditions, mesh sampling and interpolation.
The six sampled radii lie inside the high resolution block. The comparison
does not establish accuracy across an AMR interface, in structured gas
discs or in an evolved galaxy. See peak_disc_interface_1775590 for the
separate boundary test.
