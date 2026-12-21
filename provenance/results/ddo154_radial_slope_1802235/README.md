# Separating the overall rise of the DDO 154 rotation curve from local features

We use the [13 circular speeds and quoted observational errors](../ddo154_speed_scale_1801968/) at 120 to 300 arcsec. For two profiles x and y we minimize the maximum absolute speed residual in units of the error on each ring. A constant multiplier of x removes an overall amplitude difference. A multiplier A (R/R0)^b also removes a smooth power-law trend in the ratio of the speeds. The fitted slope describes the shape difference. Neither gravity law predicts such a free correction.

For any candidate maximum residual each ring gives an interval for log A + b log(R/R0). A middle ring must intersect the interval interpolated between any two enclosing rings. The most restrictive triplet gives a lower bound. The calculation constructs a single line across all 13 rings and verifies the bound by substituting its predicted velocities into the original speed residual. The adjacent-triplet statistic fits each set of three consecutive rings separately and reports the largest of the eleven minima. The adjacent-triplet statistic measures departures from a local power law across 30 arcsec.

| Comparison at 40 kpc, 128³ | Amplitude only | Amplitude and slope | Largest adjacent-triplet residual |
| --- | ---: | ---: | ---: |
| NFW plus baryons vs QUMOND, nominal SPARC stellar mass | 2.649 | 0.347 | 0.048 |
| Rational BIMOND vs QUMOND, zero twin mass | 0.107 | 0.047 | 0.013 |
| QUMOND vs observed circular speeds | 2.359 | 1.355 | 0.230 |
| NFW plus baryons vs observed circular speeds, nominal SPARC stellar mass | 2.038 | 1.218 | 0.186 |

Across the 20 kpc 64³ and 128³ meshes and the 40 kpc 128³ mesh, both nominal photometric NFW assignments give 2.20–2.90 error widths against QUMOND after amplitude adjustment. Removing a common radial slope reduces the maximum to 0.31–0.46. The largest adjacent-triplet residual is below 0.09 on all three grids. In this radial window the overall rise separates the predicted profiles more strongly than a feature confined to three consecutive rings. The error units set a scale for speed differences. The comparison assumes the adopted baryonic source, carries no radial covariance model, and gives no detection significance or model odds.

Grammar job 1802235 read the existing tables and wrote no simulation snapshots. Slopes, fitted multipliers, and limiting radii are tabulated in slopes.csv. The 256³ calculations are separate.
