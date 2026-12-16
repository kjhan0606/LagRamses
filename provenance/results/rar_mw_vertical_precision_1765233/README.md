# Measurement precision for the fixed Milky Way windows

Grammar job 1765233 verified an error-budget calculation using the
[13 fine-grid forecasts](../rar_mw_vertical_1764858). It reads no Gaia
accelerations. The geometry and source family remain fixed.

For a positive mean difference D, a one-sided Gaussian test of size
0.05 reaches 80 percent power at D / sigma_D = 2.4865. With baryon
subtraction fixed, let T_P and T_Q denote the predicted **total**
restoring force per unit height in the two windows. Equal fractional
errors f on the two totals with correlation rho give
sigma_D = f sqrt(T_P^2 + T_Q^2 - 2 rho T_P T_Q). The five positive
forecasts require f at most 0.22 to 1.39 percent for independent
errors. If both errors reach 20 percent, only the largest positive
forecast admits any physical correlation, and it requires rho at least
0.99981. The 20 percent stress test is motivated by the largest
systematics discussed in the [published Gaia DR3 analysis](https://doi.org/10.3847/1538-4357/ae7be7).
That study does not supply covariance for these apertures. The stress
test neither assumes the reported maximum in each aperture nor treats
model systematics as measured Gaussian noise. Uncertainty in the
baryonic subtraction and disequilibrium are additional terms.

The all-pairs geometry inequality retains its guarantee at q0 = 0.20
when all radii and heights gain at most 13.9 pc of symmetric support
padding. With radial padding alone the allowance is 45.5 pc. With
vertical padding alone the allowance is 20.0 pc. Padding the vertical
support by 0.25 kpc at fixed radii raises the required q0 to 0.22792.
These statements apply to arbitrary nonnegative weights with common
azimuthal support. A signed Jeans derivative stencil requires forward
propagation through the inference instead of treating its stencil
as a nonnegative measurement kernel.

The local 3 kpc acceleration volume from the
[Gaia DR3 normalizing-flow analysis](https://doi.org/10.1088/1475-7516/2025/01/021)
cannot supply the outer window. The outer window starts at R = 12.75
kpc, at least 4.55 kpc in planar distance from the adopted R_sun =
8.20 kpc. The observations report useful constraints on other
geometries. The forecast contrast in these particular apertures
still changes sign across the sampled baryonic models.
