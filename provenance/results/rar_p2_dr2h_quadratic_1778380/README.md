# Sensitivity to local structure in WALLABY J130235−113803

Grammar 1778380 reproduced the [earlier shape table](../rar_p2_dr2h_shape_1773557/)
byte for byte. It then removed a quadratic from the QUMOND minus NFW
speed difference on the selected radii, keeping the pointwise mean
fixed. We checked the residual against the projection onto the space
spanned by third differences. For the five-ring comparison we set the
central difference to zero before convolution and omitted the central
aperture. We recomputed the spectral predictions for all 1024 pairs
per stellar prescription. No negative squared streaming speeds required
clipping. No measured rotation curves entered this calculation.

| Stellar prescription | Rings | Median rms speed difference (km/s) | Ideal accuracy | Noise reduction factor for 80% |
|---|---:|---:|---:|---:|
| Constant SFR | 6 | 1.53 | 55.48% | 6.22 |
| Formed mass | 6 | 2.49 | 58.44% | 4.01 |
| Constant SFR | 5 | 0.90 | 52.92% | 11.70 |
| Formed mass | 5 | 2.40 | 57.31% | 4.63 |

For each pair we assume known nuisance parameters and spin, equal
class weights, Gaussian noise and a forced binary decision. For
whitened spectral distance d the mean of Φ(f d / 2) across draws
gives the success rate after dividing noise amplitudes by f. We solve
for f at 80% and 90% in precision.csv. These are sensitivity targets
under fixed beam, mask and templates. Additional integration cannot
remove all systematic errors. The projected signal is conditional
on the chosen smooth component and the assumed halo family.

The [imaging screen](../rar_p2_ring_inventory_1778409/) leaves this
galaxy with six radii, yet the localized signal has little predictive
power in these spectral projections. A radius count alone cannot
establish sensitivity to a distinctive gravity signature.
