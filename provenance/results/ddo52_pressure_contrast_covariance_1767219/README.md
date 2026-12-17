# Covariance of the DDO 52 pressure-corrected acceleration bend

Grammar job 1767219 uses the same 36 previously scored synthetic DDO 52 noise realizations as `../ddo52_ring_covariance_1767192`. This calculation treats the exact observable used in the primary mock score. It is post hoc, conditional on one fixed brightness profile, geometry, noise prescription and pressure model, and does not open any new observed velocity data. All fits for all four model injections were complete. Recovery JSON hashes were checked against individual artifacts and the seed plan was fixed to the existing scored split.

For each realization and ring at 36, 72, and 108 arcsec, the code reconstructs the fitted pressure correction from its stored dispersion, core radius and exponential scale. It computes `log10((v_rot^2+v_pressure^2)/R)` and subtracts the line between endpoint values in log radius. The contrast weights are `[-0.3690702464, 1, -0.6309297536]`. Every reconstructed contrast matches the corresponding stored `estimated_pressure_dex` to better than `1e-11` dex. The code independently checks that the measured standard deviation of the reconstructed contrast equals the covariance-projected standard deviation. The coordinate-to-physical-length factor cancels in the contrast.

| Injected model | Contrast SD with full covariance (dex) | Diagonal-only SD (dex) | Full / diagonal | Seed bootstrap 95% interval |
| --- | ---: | ---: | ---: | ---: |
| QUMOND | 0.0310 | 0.0308 | 1.004 | 0.829–1.161 |
| NFW plus baryons | 0.0223 | 0.0245 | 0.911 | 0.742–1.090 |
| Local vector | 0.0276 | 0.0276 | 0.999 | 0.815–1.141 |
| Smooth-force control | 0.0306 | 0.0290 | 1.056 | 0.867–1.209 |

The seed-bootstrap intervals use 5,000 resamples of the same 36 realizations and include unity for all models. The mean recovered contrast minus the fixed injected force contrast is 0.0073, 0.0133, 0.0134 and 0.0029 dex, respectively. Those offsets include the adopted beam, fitting, noise and pressure-estimation transfer and are not a decomposition of separate physical causes.

Under the fixed mock conditions the sampled covariance changes the estimated scatter of the pressure-corrected contrast by factors of 0.911–1.056 relative to discarding off-diagonal terms. The result does not justify neglecting correlations in a real galaxy or under different brightness, geometry, pressure or noise models. Variance does not include the fixed-model bias or systematic uncertainty. It is not a new independent test or a measured covariance for IC 1954. Exact matrices, input checks and bootstrap settings are in `covariance.json` and `provenance/tools/ddo52_pressure_contrast_covariance.py`.
