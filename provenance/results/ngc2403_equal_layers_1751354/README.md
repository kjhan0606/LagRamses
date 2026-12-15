# Force tolerance at vanishing mass contrast

Grammar job 1751354 finished in 12 seconds after correcting a duplicate
output key in 1751347. The 30 optima agree with all 90 expanded-library
mass contrast checks from [1751291](../ngc2403_dark_layers_1751291).
The script retains separate QUMOND and fitted Newtonian stellar M/L.
Every solution reaches the upper Newtonian limit of 0.70.

We require equal masses in the two bands of a single shell at a time.
The fits still use all 64 radii and all three force components. At
fixed spherical radius the density of every allowed component is
nonincreasing with absolute height. No positive contribution to the
contrast can cancel another. We therefore remove all components with
positive contrast before minimizing the maximum acceleration error.
The integrated volume fractions and the analytic boundary rule select
the same components. See the [mass protocol](../../ngc2403_dark_layers.md).

Minimum peak error in units of 10^-12 m/s² at 128 kpc and 62.5 pc spacing

| Shell in kpc | QUMOND M/L 0.50 | QUMOND M/L 0.70 |
|---|---:|---:|
| 2 to 8 | 8.72 | 18.01 |
| 8 to 16 | 5.61 | 5.20 |
| 2 to 16 | 11.60 | 20.98 |

The full-shell thresholds span 11.53–11.60 and 20.91–20.98 over the
five grids. Each is the smallest tolerance permitting zero contrast
in the specified library. The two sub-shell optima allow different
density profiles. Neither threshold is an observational detection
limit. A triaxial halo, a displaced disc or positive and negative
contributions to the contrast would require a different constraint.
