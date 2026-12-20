# Two rotation speeds in NGC 5105 and NGC 4897

An NFW halo reproduces both predicted QUMOND speeds in NGC 4897.
For NGC 5105 the answer depends on the allowed halo parameters and
disc masses. These are predictions from imaging. We did not inspect
the measured velocities. Neither pair passes the original 0.03 dex
match in baryonic acceleration. The [distance study](outer_distance_2026-12-21.md)
leaves that conclusion unchanged.

![Intrinsic rotation curves relative to QUMOND](results/rar_outer_fit_1798897/fit.png)

[Figure PDF](results/rar_outer_fit_1798897/fit.pdf) ·
[Field samples](results/rar_outer_speed_1798862/fields.csv) ·
[Angular response](results/rar_outer_speed_1798862/predictions.csv) ·
[Halo fits](results/rar_outer_fit_1798897/fits.csv)

Each curve shows QUMOND minus the indicated model before convolution
on the 512³ grid with the H I orientation. Dotted lines locate the two
rings. We fitted the dashed model after convolution. The shaded region
spans the nine initial halo templates at each radius. Its edges need
not follow a single halo. It is not an uncertainty interval.

## Predicted velocities

The [original plan](outer_speed_plan_2026-12-21.md) specified four pairs
and nine NFW controls before the field calculation. We added continuous
fits after examining the nine predictions. The primary radii are
40 and 68 arcsec in NGC 5105 and 44 and 76 arcsec in NGC 4897.
For the same grid and orientation as the figure, the estimated speeds
after convolution are in km/s.

| Galaxy | QUMOND | Nominal NFW plus baryons | Fitted NFW plus baryons | RMS after fit |
|---|---:|---:|---:|---:|
| NGC 5105 | 140.15, 164.02 | 126.56, 137.37 | 139.39, 151.96 | 8.54 |
| NGC 4897 | 178.37, 191.73 | 170.77, 180.00 | 178.37, 191.73 | <0.001 |

The [halo model](tools/ngc2403_external_halo.py) uses the stellar mass
to set the virial mass and a second relation to set the concentration.
We varied the forward stellar mass offset at fixed halo mass by ±0.15 dex
and the concentration offset by ±0.11 dex. Both radii share the same
halo. The fit minimizes the sum of squared speed differences from nine
starting points. With two adjustable parameters and two predictions,
a match demonstrates degeneracy. The search gives examples of fits,
without a proof of global optimality or a likelihood for either theory.

* In NGC 4897 the halo has M₂₀₀ = 2.40 × 10¹² solar masses and c₂₀₀ = 6.41.
  Applied unchanged at 48 and 72 arcsec, its speed errors are about
  0.05 and 0.72 km/s. The extra rings are close to the fitted radii
  and the beam correlates them. All six choices of grid and orientation
  admit a match at the primary pair when refitted separately.
* In NGC 5105 the fit reaches both boundaries, at −0.15 and +0.11 dex.
  M₂₀₀ = 6.03 × 10¹¹ solar masses and c₂₀₀ = 9.36. Across six separate
  refits the outer residual ranges from 11.74 to 12.10 km/s and the
  RMS ranges from 8.31 to 8.58 km/s.
* To isolate shape we separately allowed a common speed multiplier
  that enforces agreement at the inner ring. The remaining outer
  difference is 9.91–10.07 km/s for NGC 5105, with a multiplier near
  1.14. NGC 4897 again permits zero. This rescaling is a diagnostic
  and the absolute fits above never use it.

## Field and measurement model

[Grammar 1798862](results/rar_outer_speed_1798862/) used the
[stellar and gas maps](outer_imaging_2026-12-21.md) at 47.2 and 51 Mpc
respectively. We used stellar M/L = 0.5, H I plus helium, no molecular
component and no external field. We used the nearby approximation for
gas masses and did not apply a WALLABY flux correction. The exponential
scale heights are 0.30 and 0.20 kpc. Each orientation uses three periodic
grids, 256³ and 512³ in a 128 kpc box and 384³ in a 192 kpc box.
We solved for the Newtonian field and then for the additional QUMOND
potential using ν(y) = (1 + √(1 + 4/y))/2 and a₀ = 1.2 × 10⁻¹⁰ m/s².
The Newtonian accelerations agree with a vertical Fourier reduction
at 93 radii per setup to a tolerance of 2 × 10⁻⁹ relative plus
10⁻²¹ m/s² absolute. This tests the discretization internally.
Periodic boundaries and scale heights remain modelling assumptions.

The circular speed uses the mean inward acceleration over 512 azimuths.
We project circular motion onto the line of sight, convolve the
brightness and the brightness times projected velocity with the same
elliptical Gaussian, then combine the two sides of each ring using
the common rays. The measured H I image already contains the beam,
so this tests sensitivity to additional smoothing. We have not modelled
pressure support, non-circular motions or a spectral cube.
[Grammar 1798897](results/rar_outer_fit_1798897/) reconstructed all
528 pairs of speeds with a matrix acting on the sampled radial
profile. The maximum discrepancy was 2.28 × 10⁻¹³ km/s or less.

The empirical RAR curve uses a different interpolation function.
Its difference from QUMOND combines the choice of function and
the spatial structure of the field. The extra mass test below
also evaluates the local algebraic prediction with the same ν.

## Sensitivity to baryonic masses and distance in NGC 5105

[Grammar 1798908](results/rar_outer_nuisance_1798908/) solved the
three-dimensional field again for 18 combinations on the 256³ grid
using the H I orientation. Five cases were repeated at 512³, including
the nominal masses at each distance and the best fits under the three
choices of disc treatment within the original halo limits.

![Sensitivity to the assumed disc masses](results/rar_outer_nuisance_1798908/mass.png)

[Figure PDF](results/rar_outer_nuisance_1798908/mass.pdf) ·
[All fits](results/rar_outer_nuisance_1798908/sensitivity.csv) ·
[Input distances](results/rar_outer_walls_1798776/distances.csv)

Symbols give the RMS residual at the nominal H I mass on the coarser
grid. The vertical lines span gas factors 0.8, 1 and 1.2. Horizontal
offsets separate the three tests at each M/L. Both distances are
estimates from SN 2007W. Changing D scales the mass by D² and the
box size by D while the scale heights stay fixed. The two distance
estimates are correlated.

* The two models use identical masses for the blue points. The halo
  relation uses the trial stellar mass. On the 256³ grid the RMS
  spans 2.80–11.83 km/s. At 56.7 Mpc with M/L = 0.7 and gas factor
  0.8 the RMS is 2.80 km/s at 256³ and 2.83 km/s at 512³.
* For the orange points the QUMOND target uses the nominal masses at
  each distance, while the Newtonian disc varies. The smallest RMS
  found is 5.10 km/s on the 256³ grid and 5.16 km/s for the same
  case on the finer grid. A separate check holds the stellar mass
  used to assign the halo at its photometric value for M/L = 0.5
  while changing both discs together. Its best case gives 5.14 and
  5.20 km/s respectively.
* The green points use common masses and allow offsets up to ±0.45 and
  ±0.33 dex. At 56.7 Mpc with M/L = 0.7 and gas factor 0.8, a halo
  with M₂₀₀ = 4.96 × 10¹² solar masses and c₂₀₀ = 4.76 reproduces
  both speeds at 512³ (170.20 and 191.07 km/s). The offsets are
  −0.3531 dex in stellar mass and −0.0846 dex in concentration.
  This is an explicit example of degeneracy outside the original box.
  We have not measured its probability. These trials use discrete
  masses and distances and cannot supply a lower bound across all
  possible discs.

## What remains between the fitted radii?

![Predicted velocity differences in NGC 5105](results/rar_outer_interior_1798920/interior.png)

[Figure PDF](results/rar_outer_interior_1798920/interior.pdf) ·
[Ring predictions](results/rar_outer_interior_1798920/interior.csv)

[Grammar 1798920](results/rar_outer_interior_1798920/) fixed each halo
at the parameters fitted to the two end points on the 512³ mesh.
The six interior rings have the same eleven opposing pairs of rays
as the end points. At the nominal distance and masses, widening the
halo limits reduces the largest absolute interior difference on this
grid from 11.27 to 2.48 km/s. At the larger distance and the masses
that permit exact agreement at both ends, QUMOND lies 0.56–2.02 km/s
above the wider-range halo in between. The largest difference occurs at
56 arcsec. At 256³ the same halo gives 0.22–1.58 km/s. The separation
of successive samples is only 4 arcsec, compared with a projected
beam width up to 13.70 arcsec. These are correlated model predictions.
They cannot be counted as six independent measurements.

The green curve uses ν evaluated on the azimuthally averaged radial
Newtonian acceleration. The field solution uses the full vector field
before averaging. At the nominal masses on the finer grid, the speed
difference changes from −4.91 to +1.01 km/s between the end points.
Using the same interpolation function does not remove this difference.
The test includes the effects of vertical structure and averaging,
and does not isolate a single contribution to the field.

## Implication for the RAR comparison

Neither galaxy provides an independent detection. In NGC 5105 the
apparent separation depends strongly on the halo range. Testing the
remaining curvature would require external mass and distance constraints,
an H I model with correlated velocity errors, and a distribution of
halo responses to the baryons. The shifts required for the explicit
NFW match give a quantitative target for the comparison to cosmological
hydrodynamic simulations. An analytic halo fit alone cannot tell us
how frequently such a halo occurs in ΛCDM. Do not select an observed
velocity sample on the basis of the nominal 12 km/s residual.
