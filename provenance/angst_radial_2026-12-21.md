# Does the acceleration rise between rings of nearly equal baryonic force?

We tested DDO 99 and DDO 190 using the
[VLA-ANGST H I maps](results/angst_hi0_1763900/README.md) and
[S⁴G photometry](results/angst_star_1763973/README.md). Neither dwarf
meets the [common mass criterion](angst_radial_plan_2026-12-21.md)
across all eight geometries. DDO 99 shows a conditional reversal of
the acceleration gradient between QUMOND and a fixed NFW halo.
The test uses only images and simulated velocities. The targets
already entered an [exploratory study](angst_gas_morphology_2026-12-21.md).

## All six radial pairs

[Grammar 1798926](results/angst_radial_1798926/summary.json) solved
the three-dimensional Newtonian and QUMOND field equations for the
same gas and stellar maps. The two H I weightings, eight geometries
and two meshes give 32 settings. Each has stellar M/L values of 0.5
and 0.7. The first two count columns refer to these 64 trials per pair.
The last two refer to solutions inside the continuous M/L interval.
A resolved pair spans two or more deprojected H I beam FWHM. These
counts describe sensitivity to shared inputs. They are not sample sizes.

| Dwarf | Radii (arcsec) | Within 0.03 dex | Also resolved | Equal | Equal and resolved |
|---|---|---:|---:|---:|---:|
| DDO 99 | 40, 72 | 21 | 11 | 2 | 0 |
| DDO 99 | 40, 104 | 12 | 12 | 3 | 3 |
| DDO 99 | 72, 104 | 0 | 0 | 0 | 0 |
| DDO 190 | 40, 72 | 0 | 0 | 0 | 0 |
| DDO 190 | 40, 104 | 0 | 0 | 0 | 0 |
| DDO 190 | 72, 104 | 0 | 0 | 0 | 0 |

For each setting the Newtonian radial force is affine in M/L.
The [intervals](results/angst_radial_1798926/intervals.csv) follow
from the two inequalities for the force ratio, with positive
accelerations at both endpoints. No single M/L works across all
settings for any pair, even at 0.05 dex. The fitted M/L at equality
depends on the geometry, H I weighting and mesh. We recomputed
QUMOND at each [root](results/angst_radial_1798926/exact.csv).

As in [DDO 154](ddo154_equal_2026-12-21.md), we use
U = V(out) − √(R(out)/R(in)) V(in) in km/s. Its sign gives the sign
of the change in radial acceleration. Here the speeds come from
azimuthal mean forces. A constant vector acceleration cancels under
this mean. We imposed no external field in the nonlinear solver.

The three resolved roots in DDO 99 share one geometry. They occur
at M/L = 0.511 to 0.545, with U = +1.86 to +1.92 km/s in QUMOND
and −2.53 to −2.51 km/s for the photometric NFW assignment.
The scalar approximation gives zero at equality. Across all settings
at the two endpoint masses, [QUMOND](results/angst_radial_1798926/pairs.csv)
gives −1.67 to +2.04 km/s for the same 40 and 104 arcsec radii.
An assumed orientation can therefore change the predicted sign.

## Projection and pressure

[Grammar 1798936](results/angst_ringview_1798936/) used the original
reference orientation and natural-weighted mass map. It did not use
the special geometry that gives the three resolved roots.
We projected a circular-flow proxy from the local inward forces,
convolved the intensity and the velocity times intensity separately,
and fitted a constant and the first sine and cosine terms to the
resulting velocity at all 360 azimuths. A solid-body control recovered
the input speeds with a nonzero systemic offset. The two measured
beam shapes acted on either uniform emission or the natural-weighted
map. This map already has finite resolution. The calculation probes
sensitivity to further smoothing.

For 40 and 72 arcsec in DDO 99 the predicted QUMOND minus NFW
difference in U is 1.85–2.04 km/s from the ring forces and
1.86–2.15 km/s [after projection and smoothing](results/angst_ringview_1798936/projected.csv).
A [separate test](results/angst_ringview_1798936/support.csv) added
σ² d ln Σ / d ln R to the squared speed on each ring using the
[measured H I slopes](results/angst_pressure_1764029/README.md) and
constant dispersions of 8 and 12 km/s. This changes the NFW range
to −0.96 through +0.09 km/s. A sign test on its own could misclassify
that model. The pressure and beam calculations do not constitute a
combined fit or an equilibrium gas simulation.

## How well must the geometry be known?

![DDO 99 dependence on deprojection](results/angst_core_1798949/geometry.png)

[PDF figure](results/angst_core_1798949/geometry.pdf). Each horizontal
segment spans both weightings and both grids. The shaded band is
±0.03 dex. PA denotes the position angle and q₀ the intrinsic axial
ratio used to infer inclination from the light. These values label
discrete alternatives and do not give confidence intervals.

[Only two geometries](results/angst_core_1798949/geometry.csv) in DDO 99
allow the 40 and 104 arcsec pair to pass the 0.03 dex cut across both
images and grids. Both have PA 56.9°. At inclination 63.4° all M/L
from 0.5 to 0.7 pass. At 61.2° the range is 0.5 to 0.598. This pair
spans more than two beam widths even under the conservative bound.
The geometry at 57.7° and PA 53.3° used in the projection test instead
allows the 40 and 72 arcsec pair, whose separation spans just 1.66
deprojected beam widths on the natural image. A useful next constraint
is an independent estimate of the gas orientation and its variation
with radius. The present sample cannot establish a required precision
in degrees.

## Can a core reproduce the same accelerations?

[Grammar 1798949](results/angst_core_1798949/fits.csv) measured
h = gQ − gbar at each ring. A spherical mass profile that reproduces
the QUMOND speeds must enclose M(r) = r² h(r)/G there. We computed
the mean density between each pair of successively larger spheres,
starting at zero radius. All 102 trials admit nonnegative, decreasing
shell densities. Piecewise constant densities therefore suffice to
match all sampled speeds if the halo can vary freely. We did not
test equilibrium distribution functions or the cosmological frequency
of these profiles.

We also imposed the Burkert density ρ₀ / [(1 + x)(1 + x²)], with
x = r/r₀. We determined the core radius from the ratio of h at the
outermost and innermost points and fixed ρ₀ from the inner value.
Numerical integration independently reproduced the enclosed masses.
We evaluated the intermediate speeds without fitting them.

| Galaxy | Cases | Endpoint radii (arcsec) | Core radius (kpc) | Largest intermediate error per case (km/s) |
|---|---:|---|---:|---:|
| DDO 99 | 48 | 40, 104 | 0.80–1.08 | 0.325–0.917 |
| DDO 190 | 48 | 40, 104 | 0.65–0.71 | 0.005–0.059 |
| DDO 154 | 6 | 150, 270 | 4.08–5.34 | 0.594–0.965 |

DDO 99 and DDO 190 use absolute accelerations at all three radii
from two natural-weighted grids and the 8 arcsec robust-weighted
grid. The 4 arcsec robust calculation archived differences only.
DDO 154 uses the original gas profile, two scale heights and three
stellar normalizations on the finer grid. Its two intermediate radii
are 180 and 240 arcsec. No observed speeds were fitted. A contrast
with one NFW profile can appreciably overstate separation from the
larger family of spherical haloes.
