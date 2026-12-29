# Rotating the external field at a fixed distribution of neighbours

A pair of equal masses on opposite sides of the DDO 154 model produces
a tidal field with vanishing acceleration at the centre. The pair alone
gives a strong quadrupole and negligible dipole in the disc plane. Adding
a uniform Newtonian field changes both modes in QUMOND. The dipole
largely follows the imposed direction. The quadrupole is much more
sensitive to the neighbouring masses.

[Angular response](../iv_angles_1895376/angles.pdf) ·
[Rotated coefficients](../iv_angles_1895376/response.csv) ·
[Full fields on rings](../iv_harmonics_1895358/harmonics.csv) ·
[Contrasts](../iv_harmonics_1895358/summary.json)

## Numerical experiment

Grammar 1895342 used the same periodic composite mesh, density profiles
and source quadrature as [1792330](../peak_ddo154_tide_1792330/).
The box spans 256 kpc and the finest cells measure 250 pc. Two Gaussian
companions with equal masses lie at ±32 kpc on the x axis. Together they
have the same mass as the single companion in the earlier experiment.
The applied field has magnitude 0.00300984 a₀, set by the Newtonian
acceleration of that single companion at the origin. The field enters
the QUMOND source before the second Poisson solve. Each angle uses the
same baryons, including a stellar mass to light ratio of 0.5.

The seven new solves include three angles without companions, the same
angles with the pair and a reversal from 45 to 225 degrees with the
pair. The zero-field controls use the original disc and disc with the
pair. The parallel case without companions reproduces the original
uniform-field result. The [checks](checks.txt) report both solver
residuals, flux balance, central Newtonian acceleration, applied vector
and mass. The differential Newtonian force is unchanged on rotation of
the uniform field. These calculations contain no live halo or gas motion.

## Definition and interpretation

Grammar 1895358 sampled the potential gradients at 512 azimuths on each
of 12 rings, averaging the two cell layers on either side of the plane.
Let X and Y denote the Cartesian potential gradients and θ the azimuth.
The complex dipole statistic is the mean of (X − iY) exp(2iθ).
It combines the first harmonics of the inward radial and signed tangential
gradients. A constant Cartesian vector contributes zero. For m = 2 and 3
we use twice the mean inward radial gradient weighted by exp(imθ).
Reversing the applied field reverses the odd modes and preserves the even
ones within the numerical tolerance. Synthetic modes and half sampling
check the estimator.

Grammar 1895376 subtracts the corresponding zero-field coefficients
with the same neighbours. It then rotates the complex difference by
−m times the applied angle and divides by the isolated disc's mean
inward QUMOND force at that radius. The figure shows the real and
imaginary parts as percentages. At the outermost ring (7.64 kpc)
the change in the azimuthal mean uses the zero-field case with the
pair as its denominator. The baryonic profile of the host is fixed.

| Applied angle to pair | Dipole along field | Dipole across field | Change in log mean inward force (dex) |
| --- | ---: | ---: | ---: |
| 0° | 2.69% | 0.00% | −0.01043 |
| 45° | 3.19% | 0.52% | −0.01280 |
| 90° | 3.50% | 0.00% | −0.01573 |

At 45 degrees the sine term carries 2.50 per cent of the squared dipole
response summed over the rings, compared with 90.6 per cent for the
quadrupole. The rings share a galaxy and cannot give a significance
level. The finite separation of the companions produces higher spatial
derivatives as well as a tide. Replacing the pair and parallel field
with the single companion changes the outer dipole by 0.60 percentage
points. The actual distribution of neighbours matters even at nearly
equal central acceleration.

These values concern a static symmetric model and one mesh. Angular
symmetry forces the tide-only dipole to vanish here. Asymmetric matter,
a displaced centre or an evolving halo can also generate odd modes.
The result motivates a test with live discs and synthetic H I velocity
maps. It cannot establish observational detectability or distinguish
cosmologies on its own.
