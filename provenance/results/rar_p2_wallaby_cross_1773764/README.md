# Dependence of DR1 mock choices on stellar and halo assumptions

Grammar 1773764 reproduced the [matched experiment](../rar_p2_wallaby_shape_1773750)
and its individual, joint and unknown tables byte for byte. Each entry
below counts correct choices out of 768 mock six-galaxy surveys. The
same noise and evaluation draws enter different rows. No observed
rotation velocities entered.

We removed a fitted constant and slope from the intrinsic speed
difference before beam convolution. The two transformed curves share
a midpoint. S denotes the constant star formation prior. F denotes the
formed mass prior. The mixture gives S and F equal weight in likelihood
space once for the entire sample. It does not average the choices.

| Input | Classifier | QUMOND | NFW | NFW −0.11 dex | NFW +0.11 dex |
|---|---|---:|---:|---:|---:|
| S | S | 637 | 638 | 650 | 612 |
| S | F | 380 | 734 | 734 | 728 |
| S | Mixture | 612 | 659 | 671 | 631 |
| F | F | 675 | 662 | 665 | 651 |
| F | S | 724 | 492 | 517 | 467 |
| F | Mixture | 686 | 636 | 646 | 621 |

We shifted the concentration of every input NFW halo at fixed mass
by one assumed scatter in log10 concentration. The reference library
did not change. In the shape test we added only the residual of this
speed perturbation after linear removal to the transformed NFW curve.
The transformed QUMOND curve stayed fixed. We verified that the second
differences of the contrast match those of the perturbed intrinsic pair.

With S inputs and F predictions, the classifier chose QUMOND in 380 of
768 QUMOND trials and only 34 of 768 nominal NFW trials. Reversing
the priors reversed the preference. The previously measured 83–88%
accuracy depends on matching the stellar prescription. The mixture
reduced this imbalance for these two input prescriptions. This result
does not guarantee calibration for other stellar populations.

With full curves, every case gave 768 correct choices except for S
QUMOND inputs with F predictions (767). These are forced decisions
between specified mock families. The assumptions about disc geometry,
noise, pressure support, gas profiles and isolated gravity still match.
The transformed spectra are diagnostic constructs. Neither set of
scores measures the performance of a test on actual galaxies.
