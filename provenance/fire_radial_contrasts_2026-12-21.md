# When does the shape of a rotation curve trace gravity in FIRE-2?

These tests use the two [pilot galaxies](fire_native_kinematics_2026-12-21.md).
We knew their original velocity rankings before choosing the diagnostics.
This exploratory analysis is separate from the [prospective extension](fire_kinematic_selection_plan_2026-12-21.md).
The initial analysis uses no additional galaxies. A separate extension below uses three more simulations. No observed velocities enter either analysis.

## A common radial range and projected controls

[Grammar 1797054](results/rar_p2_firekin_1797054/kin.csv) uses sixteen
0.5 kpc rings from 1.5 to 9.5 kpc for both galaxies, including rings
with counterrotation or little emission. Each ring gets equal weight
in the speed comparison. We use eight azimuths at each of 40°, 60°
and 75° inclination. These are views of just two objects. The centre,
systemic velocity and geometry are known. The neutral proxy, projected
gas distribution and beam are identical in three cases.

* Gas supplies its own simulated velocity.
* Gas moves azimuthally at the total Newtonian circular speed.
* Gas moves azimuthally at the QUMOND circular speed from the baryons.

The two circular controls interpolate each curve at the cylindrical
radius of each gas cell, including cells off the midplane. They
assume linear rotation to the origin and a flat curve beyond the
last sample at 10.25 kpc. We compare the three curves **after**
projection, convolution and fitting. The comparison uses the signed
coefficient of sin(i) cos(θ) in each ring. The controls use the same
gas as the data and therefore give an optimistic estimate of what we
can learn about gravity. At 60° the signed speeds reproduce the
previous projections within 10⁻⁸ km/s.

## How much of the velocity field does rotation explain?

For this diagnostic we constrain the coefficient of each ring to be
nonnegative relative to the adopted spin. We divide the sum of
brightness times the squared fitted line-of-sight velocity by the same
sum for the centroid map. We also use the full second moment about
the systemic velocity as the denominator. The second version includes
velocity differences within each beam and along a given sightline.
Both omit thermal broadening and instrumental noise. The code verifies
that fitted rotation, residuals in the centroid map and line variance
sum to the full second moment in each ring.

| Galaxy | Median fraction for centroids | Median with line widths | Views above 0.8 for centroids | Views above 0.8 with widths |
|---|---:|---:|---:|---:|
| m11i | 0.810 | 0.525 | 15/24 | 0/24 |
| m11e | 0.295 | 0.111 | 0/24 | 0/24 |

At 1 kpc beam FWHM both circular controls pass both cuts in every view.
The [sensitivity table](results/rar_p2_firekin_1797054/counts.csv)
includes thresholds 0.7 and 0.9. Changing the beam from zero to 2 kpc
increases the number of m11i views above 0.8 for centroids from 1 to 19,
while the median fraction with line widths drops from 0.544 to 0.477.
Beam smearing can make a centroid field look more regular without
making the inferred rotation a better tracer of the force.

## Why does the lower circular speed win in m11e?

[Grammar 1797066](results/rar_p2_firebias_1797066/summary.csv) projects
the azimuthal, radial and vertical velocities separately. Let L and Q
denote the two projected circular predictions. The fitted speed
V = P + R + Z is linear in the moments of the azimuthal, radial and
vertical velocities because the flux and geometry stay fixed.
Write d = Q − L. The difference between the two squared errors is

    (V − L)² − (V − Q)² = −d² + 2d(P − L) + 2dR + 2dZ.

Positive values favour QUMOND. The table averages the contributions
over rings and then views at 1 kpc FWHM, in (km/s)².

| Galaxy | Circular baseline | Azimuthal departure | Radial | Vertical | Sum |
|---|---:|---:|---:|---:|---:|
| m11i | −337.99 | −810.43 | +0.25 | −3.64 | −1151.80 |
| m11e | −7.53 | +288.67 | −5.34 | −0.07 | +275.73 |

The azimuthal component alone gives the same ordering as the full
velocity in all 48 views. The contributions of radial and vertical
motions can cancel between views. Small means do not imply small
motions. With the simulation spin, the median RMS distances to L
and Q in m11e are 53.96 and 51.59 km/s. L and Q differ by only
2.80 km/s. QUMOND lies closer even though neither circular prediction
describes these velocities.

The projected first moment reverses the global sense of rotation in
six m11e views. Adopting that sign for the entire curve preserves
the ordering in all views. So does excluding cells outside the sampled
range of true cylindrical radii. Up to 12.6% of the m11e aperture flux
would otherwise require extrapolation at 1 kpc FWHM.

## Where does the difference between models lie?

The following comparison uses the simulation spin and 1 kpc beam.
We fit a constant and a radial slope to each curve over the same
sixteen rings. The linear trend and residual are orthogonal. Their
squared norms and squared-error differences sum to those of the full
curves. Separately we measure V(R) − [V(R − h) + V(R + h)]/2 at
h = 1 and 2 kpc wherever both neighbours exist. These contrasts
cancel a linear trend but overlap and cannot be counted as independent.

![Difference between circular predictions and gas departures](results/rar_p2_fireshape_1797074/contrast.png)

[PDF](results/rar_p2_fireshape_1797074/contrast.pdf).
Points and intervals show the median and the 16th to 84th percentiles
among views of a single galaxy. The horizontal scale is logarithmic.
[Grammar 1797074](results/rar_p2_fireshape_1797074/summary.csv) gives
these median RMS values in km/s. The last column counts views where
QUMOND has smaller RMS error than the total Newtonian prediction.

| Galaxy | Component | Q minus L | Gas minus L | Gas minus Q | Closer to Q |
|---|---|---:|---:|---:|---:|
| m11i | Full | 18.07 | 23.62 | 41.48 | 0/24 |
| m11i | Residual | 1.18 | 2.70 | 2.21 | 13/24 |
| m11i | h = 1 kpc | 0.32 | 1.44 | 1.53 | 9/24 |
| m11i | h = 2 kpc | 1.15 | 3.66 | 3.76 | 11/24 |
| m11e | Full | 2.80 | 53.96 | 51.59 | 24/24 |
| m11e | Residual | 0.70 | 7.76 | 7.59 | 18/24 |
| m11e | h = 1 kpc | 0.20 | 4.71 | 4.64 | 16/24 |
| m11e | h = 2 kpc | 0.66 | 9.93 | 9.79 | 15/24 |

A constant and a slope account for 99.6% and 93.0% of the mean squared
separation of the two circular predictions in m11i and m11e. The
remainder includes any smooth curvature as well as local structure.
Even for the 15 m11i views above the centroid threshold, QUMOND
lies closer for 7 residual curves and 6 contrasts at each spacing.
This test uses actual gas motions in a ΛCDM simulation. The ordering
depends on which radial scales enter the comparison.

## Sensitivity of the contrasts to the force calculation

The first run (1797079) failed before processing either galaxy because
a matrix replaced a Python function of the same name. After renaming
the function, [Grammar 1797084](results/rar_p2_firegrid_1797084/summary.csv)
reproduced the fine-grid results. We compare the RMS change in Q minus L
with the RMS of Q minus L itself for every direction. At h = 1 kpc,
the median ratios on halving the grid spacing from 250 to 125 pc are
0.8% for m11i and 2.7% for m11e. Increasing the side length from
64 to 96 kpc at 250 pc spacing gives 1.0% and 2.4%. Neither change
reverses the closer model in either galaxy at h = 1 or 2 kpc.
Removing the 250 pc Gaussian density filter changes the 1 kpc contrast
by 5.7% and 8.6% and reverses one ordering per galaxy.
The full m11e speed separation is more sensitive to box size (9.2%).
All runs use the same mass within 20 kpc. This does not constrain
external forces or the convergence of galaxy formation.

## Three additional galaxies

[Grammar 1797088](results/rar_p2_fireextra_1797088/contrasts.csv)
applied the same fixed aperture and 1 kpc beam to m11h, m11d and m11b.
All three galaxies already appear in the [regularity experiment](fire_projected_rotation_2026-12-21.md).
The two analyses use different masks and forward models. Here we use
the simulation spin, include every ring in the fixed range and project
both circular predictions. Counts refer to 24 views per host. Speeds
are median RMS differences in km/s.

| Host | Full separation | Separation at h = 1 | Gas minus L at h = 1 | Q closer, full | Q closer, residual | Q closer, h = 1 | Q closer, h = 2 |
|---|---:|---:|---:|---:|---:|---:|---:|
| m11h | 5.61 | 0.24 | 2.50 | 0 | 4 | 9 | 9 |
| m11d | 12.16 | 0.24 | 4.22 | 5 | 14 | 16 | 16 |
| m11b | 14.41 | 0.55 | 0.79 | 0 | 2 | 11 | 6 |

The local contrast at h = 1 kpc is smaller than the discrepancy
between simulated gas and the Newtonian circular prediction in all
five galaxies, comparing medians per host. Only m11b passed the earlier
regularity test at 60°. For its eight regular views the total field
is closer for all eight full curves and all eight residual curves.
QUMOND lies closer for four of the eight 1 kpc contrasts and one
of the eight 2 kpc contrasts. This scale dependence discourages
interpreting a small local feature on its own. It does not exclude
stronger signals in other galaxies.

## Does matching the beam remove the two reversals in m11b?

[Grammar 1797106](results/rar_p2_firebeamtest_1797106/summary.csv)
returns to the original eight 60° views and the supported rings of
[1797080](results/rar_fire_compare_1797080/comparisons.csv). It checks
the original fitted gas velocities and both RMS errors to within
10⁻⁸ km/s. It then constructs the two circular velocity maps from
the same projected, unsmoothed neutral gas positions. For the thin
disc we infer each radius from the sky coordinates and inclination.
For the 3D control we use the true cylindrical radius. We convolve
brightness and brightness times velocity separately, then fit the
same signed rotation coefficient to each map. This uses ideal
knowledge of the intrinsic surface brightness and viewing geometry.

At 2 kpc FWHM and 50 pc pixels we obtain the following median RMS
errors in km/s. The input gas always has the 2 kpc beam.

| Prediction | Total Newtonian | QUMOND | QUMOND closer |
|---|---:|---:|---:|
| Original intrinsic curves | 6.73 | 9.02 | 2/8 |
| Projected thin disc, no beam | 6.70 | 9.01 | 2/8 |
| Projected 3D, no beam | 6.34 | 9.05 | 2/8 |
| Thin disc, matched beam | 3.76 | 10.02 | 0/8 |
| 3D, matched beam | 3.63 | 10.07 | 0/8 |

At [45° and 225°](results/rar_p2_firebeamtest_1797106/views.csv)
the matched thin disc favours the total field by 2.08 and 1.21 km/s
in RMS. The same ordering holds at 100 pc pixels and when we restrict
the comparison to supported rings from 2 to 8 kpc. This restriction
reduces the largest fraction of flux from extrapolated radii from
8.35% to 2.09% or less across the two geometries and pixel sizes.

The two reversals arose from the mismatch in angular resolution in
this test. Matching the beam does not recover the true dynamics from
a disturbed velocity field, as m11e illustrates. Before fitting
observations we need to propagate uncertainties in the intrinsic gas
brightness, geometry, pressure support and correlated noise. These
are post-processing tests of external ΛCDM simulations without AGN
feedback. They do not compare two galaxies evolved under different
gravity laws or establish the accuracy of the cosmological AMR solver.
