# The outer acceleration difference in FIRE-2 m11b

The [previous beam comparison](fire_matched_acceleration_2026-12-21.md)
identified three outer pairs after inspecting m11b. This follow-up
keeps all eight original pairs and examines whether missing mass outside
20 kpc could explain the signs of the three outer differences. We also
test whether applying the interpolation function locally gives the same
prediction as solving the three-dimensional QUMOND field equation.

## Mass outside the gas aperture

[Grammar 1797148](results/rar_fire_shell_1797148/masses.csv) read positions
and masses from the original snapshot 600 and saved only the shell between
20 and 114 kpc. The latter radius is the approximate reference R200m for
[this host](results/rar_fire_profile_1795258/host.json). The nearest
coarse particle lies 226.6 kpc from the centre. Every inner position and
mass matched the previous extraction exactly. The enclosed masses and
counts agreed with the previous census at 10 pc intervals to 50 kpc and
at 114 kpc. Extending the aperture increased the gas mass from 0.802 to
1.874 billion solar masses and the dark mass from 15.91 to 44.54 billion.
The original neutral gas inside 20 kpc still supplies the emission.
This isolates the change in gravity with a fixed velocity estimator.

| Grammar job | Mass aperture (kpc) | Periodic cube side (kpc) | Cell size (kpc) |
|---|---|---|---|
| [1797157](results/rar_fire_outer_1797157/) | 20 | 96 | 0.25 |
| 1797157 | 20, 30, 40, 50 | 128 | 0.25 |
| [1797158](results/rar_fire_outer_1797158/) | 20, 50, 80, 114 | 256 | 0.50 |
| 1797158 | 114 | 320 | 0.50 |
| [1797159](results/rar_fire_outer_1797159/) | 20, 114 | 256 | 0.40 |

All calculations use the previous Gaussian mass smoothing length of
0.25 kpc. We sample the mean radial force at 256 azimuths. We reuse
the angular momentum axis and the [ring response](results/rar_fire_response_1797108/)
for all three beams, two pixel sizes and eight sightlines. The 96 kpc
box reproduces the original forces and the fitted acceleration ratios.

![Acceleration profiles and the ranges across configurations](results/rar_fire_edge_1797176/aperture.png)

In the [figure](results/rar_fire_edge_1797176/aperture.pdf) the left panel
normalizes each intrinsic force to its value at 7.75 kpc. The right panel
uses the inner member of each pair as the reference. Points show the
median projected difference at 1 kpc beam FWHM with 50 pc pixels for
a 114 kpc aperture, 256 kpc box and 0.40 kpc cells. Bars span the full
range across configurations and projections. The gas data are the same
for all mass apertures. No observational noise enters this figure.

[Grammar 1797176](results/rar_fire_edge_1797176/summary.csv) gives
D = log10(g_outer/g_inner), where the projected estimate is g = V_fit²/R.
The baryonic column refers to the intrinsic Newtonian field. The other
columns report the plotted medians.

| Radii (kpc) | Baryons | Gas | Total Newtonian | QUMOND |
|---|---:|---:|---:|---:|
| 7.75–9.75 | −0.0145 | −0.0717 | −0.0743 | +0.0214 |
| 7.75–10.25 | −0.0114 | −0.0861 | −0.0893 | +0.0298 |
| 8.25–10.25 | +0.0016 | −0.0678 | −0.0684 | +0.0284 |

All three outer pairs satisfy the original 0.03 dex baryonic tolerance
in the twelve configurations. The smallest projected QUMOND difference
is +0.0107 dex. The least negative total difference is −0.0603 dex.
At fixed 256 kpc box size, growing the aperture from 20 to 114 kpc
changes the projected differences by at most 0.00062 dex in QUMOND and
0.00280 dex in total gravity. Growing the box from 256 to 320 kpc at
fixed 114 kpc aperture and 0.50 kpc cells changes them by at most
0.000024 and 0.000112 dex, respectively ([one-variable comparisons](results/rar_fire_edge_1797176/changes.csv)).
The 0.40 and 0.50 kpc grids constrain the aperture dependence. Both
are coarser than the earlier inner force calculation. These tests do
not establish the isolated boundary limit or include a cosmological
external field.

## What gives the QUMOND slope its sign?

We compare two local estimates with the field obtained from the second
Poisson solve. For the scalar estimate we apply ν(y) = 1/2 + √(1/4 + 1/y)
to the azimuthally averaged inward Newtonian baryonic acceleration,
where y is that acceleration divided by a₀. For the local vector estimate
we use the magnitude of the Newtonian field in each direction to evaluate
ν, multiply the field vector by ν and then average its inward radial
component. Neither diagnostic enforces the QUMOND potential equation.
The full solver computes the divergence on the three-dimensional mesh
before solving for the additional potential. Near these pairs, the local
estimates and the full solution can predict opposite radial changes.

We then changed the angular distribution of the baryons at fixed
spherical mass profile. All three configurations in this control use
the same 50 kpc mass aperture, 128 kpc box and 0.25 kpc cells.
We divided each particle among [16](results/rar_fire_geometry_1797185/)
or [40](results/rar_fire_geometry_1797186/) directions. The ring control
keeps each particle's cylindrical radius and height, distributing its
mass uniformly in azimuth. The spherical control keeps its distance from
the centre, sampling equal intervals of polar cosine with staggered
azimuths. Both calculations use the original sampling plane. We checked
the mass and radii during construction. The controls change the density
alone. They make no assumption that the rearranged galaxy is in equilibrium.

[Grammar 1797194](results/rar_fire_geotest_1797194/ratios.csv) gives the
following **intrinsic** differences in dex. The first three columns after
the radii use the original particle positions. The final two columns
use the full QUMOND solve with 40 directions per particle.

| Radii (kpc) | Scalar | Local vector | QUMOND | Ring | Sphere |
|---|---:|---:|---:|---:|---:|
| 7.75–9.75 | −0.0080 | −0.0088 | +0.0228 | +0.0230 | −0.0402 |
| 7.75–10.25 | −0.0064 | −0.0072 | +0.0318 | +0.0321 | −0.0488 |
| 8.25–10.25 | +0.0006 | −0.0004 | +0.0311 | +0.0318 | −0.0371 |

The [angular sampling check](results/rar_fire_geotest_1797194/summary.csv)
changes each of the six control differences by less than 0.000009 dex.
Removing azimuthal structure changes the three QUMOND differences by
less than 0.0008 dex. The flattened axisymmetric distribution therefore
suffices to produce the rise in this example. Changing the polar
distribution reverses all three signs. The spherical Newtonian differences
now span −0.094 to −0.072 dex, outside the original 0.03 dex matching
criterion. This control preserves enclosed mass but changes the local
baryonic field. It cannot isolate flattening at fixed g_bar.

A second diagnostic compares QUMOND and the scalar estimate for **each
density separately**. Their intrinsic differences D disagree by 0.0305
to 0.0382 dex in the original disc. In the spherical control the largest
disagreement is 0.000071 dex or less. Thus a prescription using only
the local mean radial acceleration misses the rise in this disc.

These results concern one external ΛCDM galaxy at fixed time. The three
pairs share four rings and were chosen after the first inspection.
Neither repeated projections nor the force configurations increase the
sample size. The [correlated noise experiment](fire_observed_contrasts_2026-12-21.md)
also shows why counting three signs as independent evidence overstates
the discriminating power. Tests in independent galaxies must account
for the joint uncertainty in the rotation curve and the baryonic mass
map. The rearrangements provide no self-consistent QUMOND evolution.
