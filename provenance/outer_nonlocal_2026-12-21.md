# Why does the inferred extra acceleration rise in one NGC 5105 model?

The rise in the [earlier experiment](fire_ngc5105_bound_2026-12-21.md)
comes from solving the three-dimensional QUMOND equation. Applying the
same interpolation function to individual Newtonian vectors before
averaging over azimuth leaves the slope negative. The rise depends on
the assumed stellar and gas masses and weakens when the gas layer
thickens. The same experiment with NGC 4897 gives a decline in all
tested cases. These are static predictions from previously selected
images. We did not examine the observed rotation speeds.

![Radial change in the acceleration above the Newtonian contribution of the baryons](results/rar_outer_decompose_1799331/extra.png)

[Vector figure](results/rar_outer_decompose_1799331/extra.pdf) ·
[All 24 combinations of image, mass, gas thickness and grid](results/rar_outer_decompose_1799331/changes.csv)

Each line subtracts its own value at the first radius. The extra
acceleration is g_total − g_bar. Increasing extra acceleration need
not imply increasing total acceleration. The figure uses the 512³
mesh and a 0.20 kpc gas scale height. The [NFW reference](outer_speed_2026-12-21.md)
uses the nominal disc only. Grey and orange curves almost coincide.
The lower row uses M/L = 0.3 and 1.2 times the nominal gas mass.
The upper row uses M/L = 0.5 and the nominal gas mass.

## Separating the two effects

In NGC 5105 the inner and outer measurements correspond to 40 and
68 arcsec. In the lower left panel, the scalar calculation gives
a change of −4.858 × 10⁻¹² m s⁻². We evaluated the local vector
expression (ν−1)g_N using the magnitude of the three-dimensional
Newtonian field in each of 512 directions. Averaging the inward
component gives −4.772 in the same units. Solving the extra Poisson
equation gives +1.507. Thus averaging the local vectors changes this
difference by +0.087 and solving the field equation by +6.278.
The latter difference includes discretization effects.

[Grammar 1799307](tools/rar_outer_nonlocal.py) repeated the calculation
with fluxes defined at cell faces. The normal derivative spans the two
adjacent centres. We averaged centred transverse derivatives from
those cells. The divergence then matches the seven-point Laplacian
for a constant multiplier. This operator gives +1.470 with the original
simple function and +1.635 with ν(y) = 1/[1−exp(−√y)] in the source.
Here y = |g_N|/a₀, with a₀ = 1.2 × 10⁻¹⁰ m s⁻².
We checked all fluxes against a separate full-array implementation on
a random periodic field. The linear limit reproduces 1.7 times the
Newtonian field on every production mesh.

## Sensitivity to disc structure

Entries give the percentage change from inner to outer extra acceleration
on the fine grid. NGC 4897 uses 44 and 76 arcsec. The two numbers
in each entry refer to the nominal and lower M/L cases, respectively.

| Field and gas height | Original solver | Face flux, simple ν | Face flux, exponential ν |
|---|---:|---:|---:|
| [NGC 5105, 0.20 kpc](results/rar_outer_nonlocal_1799307_0/pairs_out.csv) | −5.46 / +4.56 | −5.58 / +4.44 | −4.75 / +5.00 |
| [NGC 5105, 0.65 kpc](results/rar_outer_nonlocal_1799307_1/pairs_out.csv) | −7.08 / +1.69 | −7.19 / +1.56 | −6.40 / +2.07 |
| [NGC 4897, 0.20 kpc](results/rar_outer_nonlocal_1799307_2/pairs_out.csv) | −17.34 / −15.18 | −17.38 / −15.20 | −16.07 / −14.42 |
| [NGC 4897, 0.65 kpc](results/rar_outer_nonlocal_1799307_3/pairs_out.csv) | −17.56 / −15.65 | −17.62 / −15.70 | −16.32 / −14.94 |

Each sign persists on the two coarser grids in the
[plan](outer_nonlocal_plan_2026-12-21.md). At low M/L in NGC 5105,
the original solver gives an outer speed 1.65 km/s above the example
with constant extra acceleration after matching the inner speed
and applying the H I beam. This difference falls to 0.19 km/s for
the thicker gas layer. [Grammar 1799331](tools/rar_outer_decompose.py)
checked the pairs against all 174 radial profiles. The two mass
choices change both stellar and gas masses. These calculations do
not measure the actual gas thickness, include a dynamical halo
response or constrain the external field. The signal is conditional
and neither pair satisfies the original 0.03 dex match in g_bar.
