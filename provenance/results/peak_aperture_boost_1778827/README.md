# Local acceleration scaling before spatial averaging

Grammar 1778827 applied the simple interpolating function to each
Newtonian gas cell in physical units at a = 0.01007596192292711.
For nonzero magnitude g, the vector multiplier is
(1 + sqrt(1 + 4 a0/g))/2 with a0 = 1.2e-10 m/s². Zero maps to zero.
The test checks both limits at g = 0 and g = a0. The algebraic field
is a diagnostic. Q denotes the independent QUMOND simulation.

We averaged L14 octets after scaling, applied the [two spherical
windows](../peak_fixed_pc_1778776/), and checked the unscaled vectors
against all 343 earlier positions. N denotes the Newtonian control and
A the locally scaled field. Each angle is a separate median over sites.
The relative error uses the norm of Q over all sites.

| Mesh at 729 pc | N to Q | N to A | A to Q | ‖A−Q‖/‖Q‖ | ‖A‖/‖Q‖ |
|---|---:|---:|---:|---:|---:|
| L13 | 20.317° | 8.187° | 12.184° | 22.819% | 1.06066 |
| L14 | 20.329° | 8.197° | 12.192° | 22.829% | 1.06067 |

A and N have identical directions within each native cell. Spatial
variation in the multiplier changes the directions of the compensated
vectors. The three medians need not add. Scaling just after octet
averaging instead changed the L14 result by 9.33e-8 of the Q norm.
The difference between the two resolutions of A was 0.0212% of the
L14 A norm.

After subtracting the separate means over sites, the L14 A to Q median
angle is 23.12° and the relative error is 43.51% of the centred Q norm.
[Most Q power is coherent](../peak_fixed_direction_1778809/).
These paired gas runs evolved independently. The remaining difference
can include source evolution and numerical effects as well as the
nonlocal gravitational response. The result describes a single early
region and gives no direct constraint on disc rotation speeds.
