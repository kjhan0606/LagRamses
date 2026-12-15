# Increment from C1 bends in NGC 1744 mock histories

Grammar 1759104 at 69c5434c used only the [oval-halo forecasts](../ngc1744_oval_1758197/README.md). The [calculation](../../tools/ngc1744_increment.py) reproduces the archived 24 velocity gaps before forming new statistics. Observed velocities remain withheld.

Use the six rings from 120 to 200 arcsec. Divide the two third-harmonic coefficients by C1. Add the four negative second differences of ln C1. A common normalization and exponential tilt applied to all harmonics of either prediction cancel exactly. We check this numerically and verify that the correlated bend distance equals generalized least squares after projecting out the intercept and radial slope of ln C1.

Each of the three dimensionless channels has radial covariance proportional to rho raised to the ring separation in index units. Assume independent channels. The ratio column is the log C1 noise standard deviation divided by that of either normalized third channel. The same covariance propagates through the overlapping differences. These are sensitivity scenarios without a measured covariance. For each QUMOND prediction minimize over all six halo variants separately before and after adding bends.

| Histories | Median distance gain at equal noise, independent rings | Adjacent correlation 0.368 |
|---|---:|---:|
| Separate density fits | 4.00% | 2.29% |
| Same pattern and age as the QUMOND density fit | 6.23% | 2.24% |
| All 54 matched histories per stellar reconstruction | 3.82% | 3.86% |

With equal noise, the closest halo changes in 36 of 216 matched cases for independent rings and 62 of 216 for correlated rings. The 216 cases share one galaxy and include histories with poor morphological fits. The [summary](summary.csv) gives distance ratios, not changes in classification accuracy. The distance can only increase when the new squared term is added. The size of the gain and its sensitivity to covariance matter. The fitted halos use QUMOND as their force target and have no cosmological weights.

[Nearest competitors](nearest.csv) · [All pair scores](pairs.csv)
