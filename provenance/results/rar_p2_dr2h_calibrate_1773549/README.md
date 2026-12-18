# Common thresholds for J130235 under a weak normal field

Grammar 1773549 reproduced the entire 1773437 stress table. It used the
original 1024 reference curves and a fresh noise realization for calibration
on 2048 draws. The final 1024 draw indices were excluded from both groups
and had not been scored in the earlier experiments. They come from the
same synthetic population. No resolved observations enter.

For each radial design the log likelihood ratio uses the nominal geometry,
isolated QUMOND, an unstripped statistical NFW halo and equal stellar
prior weights. Take the least favourable 2.5 and 97.5 percent tails across
the calibration cases and require a score on the appropriate side of zero.
Require the chosen model's predictive density to exceed the smallest
within-model fifth percentile. Geometry alternatives change projection,
gas intensity and pressure support at fixed intrinsic gravity. The normal
field is either zero or 0.003 a0 for QUMOND. Noise includes beam and
channel correlations. Draws share noise between scenarios.

| Rings | Truth | Correct out of 1024 | Maximum wrong | Largest simultaneous upper bound |
|---|---|---:|---:|---:|
| 6 | QUMOND | 347–615 | 20 | 3.62% |
| 6 | NFW | 394–512 | 39 | 5.95% |
| 5 | QUMOND | 284–520 | 17 | 3.23% |
| 5 | NFW | 328–484 | 33 | 5.23% |

The wrong rate divides by all trials, including inconclusive ones. The
last column uses one-sided exact binomial bounds with a Bonferroni
adjustment over 36 cases at family confidence 95 percent. The worst
case uses g-band geometry and the constant star formation prior for NFW.
The simulations do not establish a simultaneous five percent error bound.
These conditional results exclude tidal stripping, strong fields and
errors in the noise and emission models.
