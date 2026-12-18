# Sensitivity to the aperture in the fixed-gas calculation

At z ≈ 48.98 we solve QUMOND on the [ΛCDM zoom gas density](../peak_zoom_lepoch_1776336/).
We compare this field with Newtonian gravity from the same gas plus CDM.
The analysis uses a periodic 256³ grid. The parent comparison uses its
own gas and CDM at the same epoch and initial target. These calculations
do not compare the evolved gas in two different cosmologies.

Let Q and L collect the acceleration vectors after subtracting the
mean for each model. We also use half the vector difference of opposite
cells around the target, which removes a uniform acceleration. The
ratio is ||Q||/||L||. The residual is ||Q − sL||/||Q|| with the best
nonnegative scalar s for that sample. Each selection includes all
smaller radii. The rows are correlated.

| Cells | Lower-resolution CIC mass (%) | RMS ratio | Residual (%) | Opposite-pair ratio | Pair residual (%) |
|---|---:|---:|---:|---:|---:|
| 7 | 0 | 0.7132 | 11.95 | 0.7138 | 11.49 |
| 19 | 0.000414 | 0.7382 | 12.79 | 0.7380 | 12.44 |
| 27 | 0.0593 | 0.7410 | 12.59 | 0.7404 | 12.30 |
| 33 | 0.3664 | 0.7377 | 12.83 | 0.7375 | 12.45 |
| 257 | 55.43 | 0.7377 | 12.54 | 0.7372 | 11.50 |

The residual persists in the seven cells with zero local contribution
from coarse particles under [cloud-in-cell assignment](../peak_zoom_coverage_1777650/).
External mass still affects the forces. The smallest selection contains
only three opposing pairs. The last row mixes particle masses strongly.
Neither the residual nor its stability across selections establishes
a discrepancy in a galaxy rotation curve. This is one high-redshift
density peak. A comparison of resolutions also changes the gas field.
