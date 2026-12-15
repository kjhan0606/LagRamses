# Direct gas evolution after matching orientation to density

Grammar 1759175 at 8a80ee15 integrated all 192 [density-selected angles](../ngc1744_phasefit_1759160/README.md) from the same initial gas profile through 60 Myr. The [driver](../../tools/ngc1744_direct.py) uses the fitted density angle only. The velocity optimum never enters the new forcing. The two directions of comparison exchange the role of stationary and corotating halos. They use the same underlying [grid](../ngc1744_inertial_1759139/README.md). Neither QUMOND nor measured velocities enter this diagnostic.

| Target rotation | Contrast | Median endpoint shift | Third RMS before (km/s) | Third RMS after (km/s) | Median fraction retained |
|---|---:|---:|---:|---:|---:|
| Stationary | 0.1 | +22.10° | 0.1992 | 0.0982 | 0.4930 |
| Stationary | 0.2 | +22.10° | 0.3981 | 0.1962 | 0.4937 |
| Stationary | 0.3 | +22.10° | 0.5959 | 0.2943 | 0.4943 |
| Corotating | 0.1 | −22.10° | 0.1992 | 0.0982 | 0.4933 |
| Corotating | 0.2 | −22.10° | 0.3981 | 0.1962 | 0.4934 |
| Corotating | 0.3 | −22.10° | 0.5959 | 0.2942 | 0.4946 |

In all 192 cases both the H I density mismatch and the raw third-harmonic velocity gap decrease. The maximum absolute change in the predicted RMS gap relative to the interpolation is below 0.000018 km/s. The small interpolation error supports the reported residual at fixed contrast, age, gas grid and damping. It does not establish that the residual would survive adjustment of these quantities or observational errors.

In particular, the roughly 49% retained here measures the residual of two Newtonian halo histories. It is distinct from the [QUMOND to halo separation](../ngc1744_memory_1759145/README.md). The unknown halo orientation and pattern speed must both be propagated in that comparison.

[Direct matches](products/direct.csv) · [Summary](products/summary.csv) · [Ring coefficients](products/rings.csv) · [Integration checks](products/checks.csv)
