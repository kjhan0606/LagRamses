# NGC 2403 with flexible oblate densities

Grammar 1751257 completed all 120 linear programmes in 10 seconds.
The forces and spherical checks come from 1751178 and 1751246.
Each column in the design matrix gives the field of a homogeneous
spheroid normalized by GM/a². Nonnegative coefficients give densities
nonincreasing along each ray. The axes include all 64 sampling radii
and 40 logarithmically spaced values from 0.25 to 80 kpc.
The field uses the confocal integral evaluated with Carlson RD.
Tests cover the interior and exterior fields, the analytic spherical
limit and the recovery of a synthetic mixture.

The file oblate.json stores weights in m/s², ordered by decreasing
component axis ratio then increasing equatorial semiaxis. Each fit
uses the prefix of ratios ending at min_axis_ratio. Residual rows give
QUMOND minus the fitted field for midplane radial acceleration and
restoring accelerations at 0.5 and 1 kpc, in increasing spherical radius.

At 128 kpc with 62.5 pc cells, errors in units of 1e-11 m/s² are

| Rings | Target M/L | Spheres | q ≥ 0.6 | q ≥ 0.1 |
|---|---:|---:|---:|---:|
| 64 | 0.50 | 1.841 | 1.409 | 0.314 |
| 64 | 0.70 | 3.677 | 2.333 | 0.269 |
| 26 outer | 0.50 | 1.115 | 0.935 | 0.238 |
| 26 outer | 0.70 | 1.059 | 0.844 | 0.210 |

The fitted Newtonian M/L moves from 0.70 for spheres to 0.50 for the
widest mixture. Axis ratios describe individual components. The fit
places no prior on the abundance of very thin dark components or on
the dynamical stability of a composite density. Each feasible solution
gives an upper bound on the minimum mismatch for more general haloes.
No observed vertical accelerations enter the optimization.
