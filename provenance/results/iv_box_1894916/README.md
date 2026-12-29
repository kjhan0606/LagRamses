# Periodic images and the vertical structure of the DDO 154 gas model

[Grammar 1894916](summary.json) compares three boxes at a fixed cell
width of 156.25 pc. The stellar profile, the excess gas mass in each
column above the uniform floor and the pressure per unit gas density
at each radius are fixed. For the forces we use the 20 kpc reference
units in every box. Changing the box does not rescale the galaxy.

In the fixed test each box contains the same [initial states](../iv_equilibrium_1894890/).
We extend the gas floor uniformly. In the adjusted test we redistribute
the gas vertically in each box using the same isothermal prescription
and solve the full QUMOND equation on every iteration. The residual in
the column iteration is below 1e−6 in relative mass and below 5e−6 in
every column in the measured radial range. The solver uses cosine
transforms along x and y to impose the reflection symmetry of the
disc and a periodic Fourier transform along z. The 20 kpc potentials
agree with the full three-dimensional periodic reference within
3.5e−13 in relative L2. Neither calculation tests AMR boundaries.

## The gas layer

At 5.876 kpc the centroid in the direction perpendicular to the
stellar plane changes less than the thickness of the strong-field
candidate. Thickness is the RMS distance from the local gas centroid.
The field points along positive z.

| Box (kpc) | Weak z (kpc) | Strong z (kpc) | Weak thickness (kpc) | Strong thickness (kpc) |
| ---: | ---: | ---: | ---: | ---: |
| 20 | −0.233 | −1.338 | 0.491 | 1.418 |
| 30 | −0.256 | −1.315 | 0.508 | 1.256 |
| 40 | −0.259 | −1.307 | 0.510 | 1.213 |

The offsets describe static gas solutions in a prescribed stellar
potential. In particular, the stars cannot move in response to the gas.
A [separate force test](../iv_balance_1894922/README.md) measures the
acceleration the stars would experience. The absolute offsets are not
predictions for a live stellar disc.

## Radial acceleration

For each box we use the same adjusted weak-field gas and fixed stars
for all three force calculations below. We compute D from the inward
radial force averaged through the gas column, with the same weighting
for the baryonic Newtonian reference. D is the outer minus inner mean
log residual from the empirical RAR. The field switch changes the
Newtonian external acceleration from 0.003 to 0.03 a₀. The spherical
NFW density enters the periodic Newtonian solve together with the
baryons. Its finite table is set to zero beyond its last radius.

| Box (kpc) | Weak QUMOND D | Strong QUMOND D | NFW D | Strong minus weak | NFW minus weak |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 20 | +0.06313 | −0.09076 | −0.13794 | −0.15389 | −0.20107 |
| 30 | +0.06554 | −0.08216 | −0.10763 | −0.14769 | −0.17317 |
| 40 | +0.06540 | −0.08062 | −0.09713 | −0.14602 | −0.16254 |

All entries after box size are in dex. A 20 kpc box exaggerates the
separation between the strong-field case and the periodic halo
relative to the larger boxes. The NFW contribution requires an
independent spherical force check before using this separation to
assess detectability. No gas has evolved between the force evaluations.
The NFW model has no live dark matter.

[Ring data](rings.csv) · [20 kpc](box20.json) · [30 kpc](box30.json) ·
[40 kpc](box40.json)
