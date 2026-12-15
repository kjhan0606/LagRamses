# Matched stellar dispersions before the L8 failure

Grammar 1756112 (2be48c2) used only steps 3–5 of the original
[failed L8 trajectory](../qumond_liveeight_1756061/failure.md)
and the L6 and L7 controls. The batch marker PREFIX_ONLY applies
only to this diagnostic. The analysis reproduced all 36 previously
tabulated matched L6 and L7 measurements. It checked the logged
native covariance tensors, counts and velocity decisions for 1752
dense sites across the three levels and three times.

At step five 0/8, 23/64 and 126/512 sites pass the native velocity
cut in L6, L7 and L8 respectively. No sites passed in steps 3 or 4.
The L7 and L8 sink positions at the end of step five differ by
13.378 proper kpc. Both positions are selected retrospectively.

| Centre of 5 proper kpc cube | L6 | L7 | L8 |
|---|---:|---:|---:|
| L7 birth position | 17.39 (4) | 20.40 (16) | 86.03 (256) |
| L8 birth position | 17.57 (4) | 20.97 (32) | 21.63 (150) |

Entries give the largest mass-weighted Cartesian dispersion in km/s
and particle count. At the L8 position, subtracting a fitted affine
velocity field reduces L7 and L8 to 18.80 and 17.78 km/s. At the L7
position the corresponding residuals are 16.02 and 55.18 km/s.
The fit includes a constant and three spatial slopes per component,
uses the same mass weights and reports the largest residual RMS.
It requires full rank and eight stars. Fitting in sample reduces
variance even for random velocities, especially in small samples.
The residuals are descriptive and do not define a new seed criterion.

The shared birth step hides large spatial differences in this imposed
counterflow. There is no demonstrated convergence of the selected site
or of the velocity field. The fixed cubes do not apply the gas and
exclusion criteria. This test cannot infer seed positions in observed
galaxies or validate an RAR prediction.

[Matched regions](common.csv) · [Native sites](native.csv) · [Log](summary.txt)
