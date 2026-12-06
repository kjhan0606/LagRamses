# DDO 52 prospective circular-speed comparison

Grammar job 1662465 completed in 9 s with exit code 0:0. The scorer verified the frozen prediction and Iorio et al. data-release checksums before reading the three registered circular speeds. No force calculation or snapshot was needed. [Accounting](slurm_accounting.txt) · [Frozen prediction](../ddo52_fixed_field_1657967/frozen_prediction.json) · [Scorer](../../tools/ddo52_feature_score.py)

| Radius (arcsec) | Published circular speed (km/s) | Reported marginal error (km/s) |
| --- | ---: | ---: |
| 36 | 34.82 | 2.73 |
| 72 | 43.82 | 4.36 |
| 108 | 53.20 | 4.46 |

The observed three-ring curvature is −0.03260 dex. The primary natural-map predictions are −0.04378 dex for QUMOND and +0.01013 dex for the nominal NFW halo plus baryons. The nominal DC14 model gives +0.02838 dex with the same map. The absolute residual is smaller for QUMOND in all 36 shared-map cases. Varying each speed within its reported marginal error gives a curvature interval from −0.19195 to +0.12395 dex. Both predictions and the midpoint are inside the interval in all 36 cases. The ranking also remains unresolved in all 72 comparisons with independently selected maps.

The interval assigns no joint confidence level. The propagated first-order standard deviation is 0.10105 dex under independent speed errors. Holding the reported marginal errors fixed and allowing arbitrary correlations gives a first-order standard deviation between 0.01535 and 0.15750 dex. The released ring table supplies no covariance matrix for the three speeds. [Score and all sensitivity cases](score.json)
