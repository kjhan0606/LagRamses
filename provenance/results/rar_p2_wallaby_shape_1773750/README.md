# Joint DR1 mock classification with unknown draw and rotation sign

Grammar 1773750 reproduced both [ideal tables](../rar_p2_wallaby_shape_1773738)
byte for byte. The likelihood integrates over both rotation signs for
each galaxy. It averages over joint draws within each of five distance
groups and multiplies the group likelihoods. The first 384 or 768 draws
serve as reference predictions. Each group uses a permutation of the
other 768 draws for evaluation. Both library sizes use identical noise,
signs and mock inputs. The results reuse galaxies and draws across tests.

After linear removal the 768-draw library gave the following numbers of
correct choices in 768 trials for each input model.

| Stellar prior | QUMOND input | NFW input |
|---|---:|---:|
| Constant SFR | 637 (82.94%) | 638 (83.07%) |
| Formed mass | 675 (87.89%) | 662 (86.20%) |

With 384 reference draws the counts were 624, 645, 672 and 662. The
full curves gave 768 correct choices in every case. This idealized result
needs tests with mismatched assumptions. The mock generator and classifier
share geometry, stellar prior, noise law and the same family of predictions.
The experiment requires a choice even when both fits are poor. It differs
from the earlier first-moment analysis which allowed inconclusive results.

The synthetic shape test uses a shared midpoint built from both gravity
models. It does not subtract a fitted trend from observed velocities.
We cannot infer an observed gravity preference, detection significance
or the location of an individual feature from this experiment. No observed
rotation speeds entered. Astropy reported legacy zero-padded PC matrix
keywords. The spectral first moments and covariance matrices matched the
archived pilot calculations.
