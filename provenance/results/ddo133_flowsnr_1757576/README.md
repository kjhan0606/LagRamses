# DDO 133 residual recovery with off-source noise

Grammar 1757576 at be548432 uses [noisy line fits](../ddo133_flownoise_1757550/README.md) and the [corresponding noiseless projections](../ddo133_beamflow_1757419/README.md).

## Two different questions

First grant exact knowledge of the centre, map, epoch and halo. For each direction add noise on the injected side only. Against the exact opposing curve, retain the QUMOND minus halo sign convention. Compute four bends as the negative second differences of log10 C1, equivalent to the middle minus neighbour mean of twice log10 C1. Compare each noisy residual vector with the noiseless residual at the same settings. Each direction uses 6,912 correlated placements including 60 Myr. The peak index maximizes absolute residual. A signed peak also requires agreement at that index. This diagnostic does not classify an unknown galaxy.

Then withhold one gas gravity map, one noise corner and both test ages. Use the other three maps, both centres, 60 Myr and the other three corners for covariance and calibration. Within each beam use the original three candidate families at twelve ages, replacing 30 and 90 Myr coefficients by linear interpolation between adjacent epochs. A test spectrum is compared to both centres. The candidate maps share observations and some are transformations of the same map. This is a conditional check of nuisance sensitivity, not independent validation.

Whiten using within-condition covariance with 10 percent diagonal shrinkage. Each acceptance radius is the largest group-specific 104th ordered own-family distance among 108 placements. Accept QUMOND and the combined NFW/DC14 family separately. Each source-age cell has 2,304 placements. The proposed criterion requires at least 1,844 unique correct decisions and at most 115 unique wrong. Ambiguous and rejected trials do not count as correct.

## Results

The RMS bend gap is 0.00253 dex against NFW and 0.00296 dex against DC14. The corresponding noise errors span 0.00361 to 0.00525 dex. None of the six bend tests meets the proposed criterion.

| Injected field | Myr | Bend correct only | Wrong only | Both | Neither | Full C1 correct only | Third harmonic correct only |
|---|---:|---:|---:|---:|---:|---:|---:|
| QUMOND | 30 | 181 | 46 | 2039 | 38 | 1768 | 1824 |
| NFW | 30 | 354 | 0 | 1949 | 1 | 2292 | 1929 |
| DC14 | 30 | 814 | 3 | 1367 | 120 | 2071 | 963 |
| QUMOND | 90 | 24 | 90 | 2178 | 12 | 2147 | 1975 |
| NFW | 90 | 677 | 0 | 1624 | 3 | 2295 | 1890 |
| DC14 | 90 | 869 | 1 | 1319 | 115 | 2115 | 2123 |

## Astra direction review, 2026-12-16 KST

Stop tuning the DDO 133 estimator. Full C1 includes velocity normalization and slope. Test the incremental information in bends after matching those quantities in independent mock galaxies, comparing the third harmonic alone with the third harmonic plus bends. Include responsive non-spherical halos and non-circular gas motion. Require predictions of location, sign and amplitude before inspecting target velocities. If bends add no predictive value, drop the primary local RAR claim even if another statistic meets the decision criteria. These simulations cannot establish a preference for a cosmological model.

[Decisions](products/summary.csv) · [Folds](products/folds.csv) · [Bend recovery](products/residuals.csv)
