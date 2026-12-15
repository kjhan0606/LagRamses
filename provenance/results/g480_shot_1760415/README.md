# NGC 1744 two-bend sensitivity to halo particle mass

Compare [resolved stellar fields](../ngc1744_centres_1751479/README.md) across the existing [mesh and period](../ngc1744_centre_grids_1751504/README.md) and [background and fill choices](../ngc1744_sky_1751511/README.md). Keep all four reconstructions and both triples, 120–152–184 and 136–168–200 arcsec. Use the QUMOND minus spherical NFW difference of opposite-sector acceleration contrasts before beam convolution. The 32 variants per triple share one galaxy. The table omits the duplicated nominal sky entry. Grid changes and sky changes were tested separately.

## Independent particle calculation

The [estimator](../../tools/g480_shot.py) assumes independent equal masses drawn from the photometric NFW halo truncated at its tabulated R200. Each particle produces a Plummer-softened radial acceleration. Use the original eleven rays on each side and the same log-radius interpolation as the gravity comparison. The spherical mean cancels between opposite sectors. Hold the stellar and gas contribution fixed. The two gap predictions are taken from the archived tables without applying any new softening to them.

For evaluation radius r, source radius s and softening e, set A = r² + s² + e² and D = (A + sqrt(A² − 4r²s²))/2. The softened inverse distance has Legendre coefficients (rs/D)^l / sqrt(D). Take their negative radial derivatives. For each odd degree combine the three radii with signed weights, then take the outer product of the two bend responses. The isotropic angular average multiplies this by four times the mean of the Legendre polynomial over all 121 pairs of rays on one side, divided by 2l+1. Even degrees cancel. Integrate against G² times particle mass times shell mass. This retains covariance across radii and directions.

## Numerical checks and results

Direct angular quadrature checks the radial coefficients for both interior and exterior particles and a softened near-ring case. Grammar 1760411 stopped at a relative covariance change of 6.99 × 10⁻⁵, above the 10⁻⁵ limit. Grammar 1760415 at 0f1eb727 subdivided the radial tails geometrically and compared 24 and 48 quadrature nodes per interval with odd degrees through 1535 and 3071. The [relative covariance changes](summary.txt) were below 10⁻¹². This checks numerical integration within the assumed model.

[All results](noise.csv) report SI accelerations. The table uses 10⁻¹³ m s⁻² for the two L12 RMS columns. The ratio divides the sampling RMS by the absolute gap in each variant.

| Plummer length (kpc) | RMS at 152″ | Ratio at 152″ | RMS at 168″ | Ratio at 168″ | Correlation |
|---|---:|---:|---:|---:|---:|
| 0.125 | 1.414 | 0.070–0.578 | 1.247 | 0.204–9.198 | 0.113 |
| 0.250 | 1.111 | 0.055–0.454 | 0.975 | 0.160–7.192 | 0.187 |
| 0.500 | 0.765 | 0.038–0.313 | 0.672 | 0.110–4.958 | 0.312 |
| 1.000 | 0.394 | 0.020–0.161 | 0.348 | 0.057–2.564 | 0.503 |

At 152″ the signed gap spans +2.446 to +20.138 in these units. At 0.125 kpc the weakest case requires about 1.59 million independent halo particles within R200 just for equality of sampling RMS and absolute gap. At 0.25 kpc the corresponding count is about 981,000. Increasing softening can also erase physical structure. The calculation holds the model signal fixed and cannot optimize softening. At 168″ the gap spans −3.176 to +6.104. Photometric uncertainty allows a sign reversal even in the continuum limit.

## Interpretation

All counts assume a fixed smooth profile. The L11, L12 and L13 columns use the [parent particle mass](../ngc1744_parent_1758264/products/mass.csv) divided by 512, 4096 and 32768. These denote particle mass only. The simulated volume is 25 Mpc/h across. With h = 0.6736 the [initialization cap](../g480_read12_1758889/effective.nml) of level 12 corresponds to about 9.06 comoving kpc. It cannot resolve the 1.44 kpc physical ring spacing at z = 0. At that epoch levels 17 and 18 have nominal widths around 0.283 and 0.142 kpc. A Plummer length is not a calibration of AMR force resolution. A late zoom needs an explicit force refinement study at fixed particle mass, checks of the actual occupied levels and coarse particles near the rings, and a comparison of gravitational response across resolution.

The [grid](../ngc1744_centre_grids_1751504/products/ray_matching.csv) and [photometric](../ngc1744_sky_1751511/products/ray_matching.csv) screens give zero raw-frame matches at 0.05 dex for either resolved triple. These apertures only test numerical sensitivity. The model excludes physical asymmetry, correlated particle positions, substructure, beam and gas response, feedback and observational noise. The count at equal RMS gives a reference scale without a detection probability. No observed velocities entered.

Verify the retained records with sha256sum -c artifacts.sha256. Input paths in parents.sha256 are relative to the job directory at the recorded revision.
