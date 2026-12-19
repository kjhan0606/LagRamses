# Power after removing local linear gradients

Grammar job 1782807 used the same pilot data as 1782802. Fit each velocity
and acceleration component to a constant and three Cartesian coordinates
using the same gas mass weights within each block. Average the dot product
of the residuals over the entire sampled gas mass. The code checks both
variance decompositions and the covariance decomposition. It tests a pure
linear field and an added quadratic with known residual covariance.

At a = 0.01007596192292711 the 128-cell block spans about 11.66 physical kpc.
The denominator below already excludes the bulk motion of that block.

| Model | Internal W/kg | Residual W/kg | Residual fraction (%) |
|---|---:|---:|---:|
| QUMOND | 8.400e-12 | 1.169e-15 | 0.0139 |
| Newtonian baryons | 9.650e-13 | 1.443e-16 | 0.0150 |
| ΛCDM | 8.994e-8 | 1.408e-8 | 15.66 |

The QUMOND to Newtonian baryon ratio is about 8.10 after the fit, but
both residuals are small. A factor near 16 in QUMOND residual power when
doubling width from 64 to 128 cells is consistent with smooth curvature.
The fit removes physical tides too. The residual need not imply collapse.
The ΛCDM branch differs in initial structure, expansion and matter sources.
These stored fields alone cannot isolate a gravity-law effect, establish
a force epoch match within a time step, or predict a late-time RAR.

Calibrated checks 1782815 and 1782816 follow jobs 1782804 and 1782805.
