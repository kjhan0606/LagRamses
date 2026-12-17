# Covariance of recovered DDO 52 mock ring speeds

Grammar job 1767192 reanalysed the 36 already scored test-noise realizations of `../ddo52_natural_score_1765015`. This is a post-hoc descriptive calculation on a single synthetic DDO 52 configuration. The seed assignment and scorer were not changed, and no new observed velocity data were opened. All 36 realizations of each of the four input force models had complete recovered fits. Input recovery JSONs were checked against their individual job manifests and the frozen split and membership files were hash-verified.

The input model and geometry were held fixed across seeds. For the 36, 72 and 108 arcsec rings, the code subtracts the fixed injected first cosine harmonic from the fitted rotational speed. It estimates the three-ring covariance from the 36 paired noise realizations. The rotation speeds are the fitted speeds before pressure correction. The tested quantity is the speed bend `B=v72-(v36+v108)/2` in km/s. It is not the nonlinear pressure-corrected acceleration contrast in dex reported in Paper I.

| Injected model | Ring error standard deviations (km/s) | Bend standard deviation with full covariance (km/s) | Diagonal-only estimate (km/s) | Full / diagonal |
| --- | --- | ---: | ---: | ---: |
| QUMOND | 1.114, 1.199, 1.283 | 1.480 | 1.469 | 1.008 |
| NFW plus baryons | 1.035, 0.950, 1.347 | 1.149 | 1.274 | 0.902 |
| Local vector | 0.714, 1.033, 1.692 | 1.380 | 1.382 | 0.999 |
| Smooth-force control | 0.410, 0.870, 1.162 | 1.112 | 1.066 | 1.043 |

The percentile intervals from 5,000 bootstrap resamples of the 36 seeds are respectively 0.833–1.163, 0.723–1.093, 0.813–1.143, and 0.854–1.198 for the full/diagonal ratio. The intervals describe resampling uncertainty conditional on this finite mock ensemble. All include one. The apparent weak effect of off-diagonal covariance in this particular speed contrast does not establish independent ring errors generally. The fitted speed errors also have nonzero sample mean relative to the fixed injected first harmonic, and a variance alone does not account for such offsets.

The result is not a covariance measurement for IC 1954, a posterior over real DDO 52 gas kinematics, or a simulation of geometry uncertainty, warps, noncircular motions, or the fitted pressure correction. It must not be substituted for a velocity-cube covariance in an independent-galaxy test. The 36 realizations were previously scored and are not a new blind confirmation. Source code, exact covariance matrices, mean offsets, random seed, bootstrap intervals, and all numerical outputs are recorded in `covariance.json` and `provenance/tools/ddo52_ring_covariance.py`.
