# DDO 52 prospective circular-speed comparison

Grammar job 1662465 completed in 9 s with exit code 0:0. The scorer verified the frozen prediction and Iorio et al. data-release checksums before reading the three registered circular speeds. No force calculation or snapshot was needed. [Accounting](slurm_accounting.txt) · [Frozen prediction](../ddo52_fixed_field_1657967/frozen_prediction.json) · [Scorer](../../tools/ddo52_feature_score.py)

| Radius (arcsec) | Published circular speed (km/s) | Reported marginal error (km/s) |
| --- | ---: | ---: |
| 36 | 34.82 | 2.73 |
| 72 | 43.82 | 4.36 |
| 108 | 53.20 | 4.46 |

The observed three-ring curvature is −0.03260 dex. The primary natural-map predictions are −0.04378 dex for QUMOND and +0.01013 dex for the nominal NFW halo plus baryons. The nominal DC14 model gives +0.02838 dex with the same map. The absolute residual is smaller for QUMOND in all 36 shared-map cases. Varying each speed within its reported marginal error gives a curvature interval from −0.19195 to +0.12395 dex. Both predictions and the midpoint are inside the interval in all 36 cases. The ranking also remains unresolved in all 72 comparisons with independently selected maps.

The interval assigns no joint confidence level. The propagated first-order standard deviation is 0.10105 dex under independent speed errors. Holding the reported marginal errors fixed and allowing arbitrary correlations gives a first-order standard deviation between 0.01535 and 0.15750 dex. The released ring table supplies no covariance matrix for the three speeds. [Score and all sensitivity cases](score.json)

## Post-score sensitivity to each circular speed

Use the archived central speeds and the natural-map nominal NFW pair
in [score.json](score.json). The original score and frozen predictions
remain unchanged. The calculation below conditions on the measured
central speeds. The prospective precision scale assumed a central
contrast exactly equal to a model prediction.

Write t = log(2)/log(3) and w = (t−1, 1, −t). The distance from the
measured contrast to the midpoint is d = −0.0168262123 − (−0.0325995011)
= +0.0157732888 dex. Holding two speeds fixed, a shift of
V_i [10^(d/(2 w_i)) − 1] in the remaining speed produces a tie.

| Radius | Shift to tie (km/s) | Reported marginal error (km/s) |
| --- | ---: | ---: |
| 36″ | −1.672 | 2.73 |
| 72″ | +0.803 | 4.36 |
| 108″ | −1.509 | 4.46 |

Each individual interval permits a ranking reversal even with exact
measurements at the other two central speeds. Improving only the outer
ring cannot guarantee a ranking under independent bounded variations.

Let f multiply the three published error bounds e_i. The upper corner
moves the curvature by 2 sum_i w_i log10(1 + sign(w_i) f e_i/V_i).
At f = 0.100 the shift is 0.0157365 dex. At f = 0.101 the shift is
0.0158937 dex. The tie lies between the two scales. To guarantee the
original ranking at the same central values under the box assumption,
the common error multiplier must lie strictly below the tie. A coherent
fractional calibration change cancels exactly. No confidence level,
observing time or model preference follows from the multiplier.
The fixed-angle refit changes the central values themselves.

The [scorer](../../tools/ddo52_feature_score.py) now returns the
conditional shifts and the joint scale when a tie lies in the error
box. The [tests](../../../tests/test_ddo52_feature_score.py) recover
known boundaries in both directions and reject altered predictions.
