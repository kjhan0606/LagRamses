# Map sensitivity of DDO 133 gravity residuals

Use the [four new common-beam solutions](../ddo133_beamforce_1757387/README.md) and the original robust and natural solutions. For each centre hold the stellar map, M/L 0.3 and halo fixed across gas inputs. Compare six radii from 110 to 165 arcsec at 11 arcsec spacing. At each interior radius take the centre minus the average of the two neighbours. The RMS covers four overlapping bends. These are correlated deterministic contrasts.

For spherical NFW and DC14 use the nominal stellar-mass assignment and log10 of the ratio of the mean inward QUMOND acceleration to Newtonian baryons plus the halo. The table of speeds uses the circular-speed proxy from the monopole without gas pressure or projection. For the complex second harmonic compare QUMOND and Newtonian baryons with either a spherical halo or the same four-zone perturbation fitted to the robust map for that centre. Divide all harmonics by the original robust QUMOND monopole at the corresponding radius. The original four-zone residuals reproduce the [particle error benchmark](../ddo133_bendcov_1757093/README.md).

The map path is robust → smoothed → normalized → natural. It isolates smoothing, global gas rescaling and remaining spatial differences in that order. The last step includes any residual imaging or masking effects. The three signed shifts sum to the full shift. Their norms need not add. Each ratio divides an RMS shift by the original robust RMS gravity difference. These tests supply sensitivity estimates for static fields. No noise distribution, dynamical halo response or measured velocities enter.

Grammar 1757396 at 48396c25 completed in eight seconds. Values below give the original RMS bend and the RMS change relative to that baseline. Monopole values use dex. The radial and tangential entries use dimensionless second harmonics with the fitted four-zone halo.

| Centre | Comparison | Robust RMS | All map changes | Matched beam and mass, remaining change |
|---|---|---:|---:|---:|
| P3 | NFW | 0.005566 | 22.3% | 8.4% |
| Iorio | NFW | 0.003642 | 20.2% | 10.8% |
| P3 | DC14 | 0.003118 | 27.6% | 11.5% |
| Iorio | DC14 | 0.002100 | 22.4% | 13.8% |
| P3 | Radial | 0.015544 | 47.8% | 13.1% |
| Iorio | Radial | 0.010111 | 38.8% | 15.8% |
| P3 | Tangential | 0.003902 | 29.6% | 9.8% |
| Iorio | Tangential | 0.003517 | 24.0% | 9.1% |

The four NFW relative bends are positive for both native maps and centres. The largest lies at 132 arcsec under P3 and 154 arcsec under Iorio on either map. With DC14 the Iorio 121 arcsec value changes from +0.000053 to −0.000450 dex. At 132 arcsec DC14 gives opposite signs for the two centres on both native maps. The quantitative result therefore depends on the comparator and geometry. Keep the full vector across centres and propagate the map changes through gas dynamics before assessing observational discrimination. These are uniform periodic fields with no AMR validation.

[Residuals by radius](products/bends.csv) · [Map path and RMS ratios](products/summary.csv) · [Circular-speed proxies](products/rings.csv)
