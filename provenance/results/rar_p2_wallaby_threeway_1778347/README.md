# Testing a straight control alongside two gravity models

Grammar 1778347 reused the six [DR1 pilot maps](../rar_p2_wallaby_transfer_1775550/).
All velocities are synthetic. The experiment tests whether a model
choice persists when all classes can use the same two straight trends.
We fitted a line to each model draw at the sampled radii. Each reference
curve adds the QUMOND residual, the NFW residual or zero to either line.
We then apply the same pressure prescription, beam and channel response.
Spectral noise follows the beam and Hanning covariance. The code checked
the original first moments and tested the likelihood against direct
Gaussian sums. Astropy warned about the old spelling of PC matrix keys.

We give each trend and rotation sign equal probability per galaxy.
We average the likelihood over 768 shared draws within a distance group,
multiply across five groups and average over two stellar prescriptions
for the survey. The other 768 draws provide mock inputs. Within each group
the input draw is shared, and groups use separate permutations. Noise
and spin are paired across tests. Earlier analyses used these draws.
No independent galaxy or observed rotation measurement enters.

[Grammar 1778364](../rar_p2_wallaby_decisions_1778364/) checked all
108 confusion rows against the saved scores. It supersedes 1778351 by
counting inconclusive cases directly instead of subtracting rounded
fractions. Each entry below averages the correct classification rate
over equal numbers of QUMOND and NFW inputs. The ordinary decision
selects the largest of three likelihoods. The last three columns require
a normalized weight of at least 0.90 under equal prior class weights.
This illustrative threshold has no external calibration.

| Input stellar prescription | Original | Exchanged lines | Midpoint line | Original correct at 0.90 | Wrong gravity at 0.90 | Neither gravity at 0.90 |
|---|---:|---:|---:|---:|---:|---:|
| Constant SFR | 76.76% | 86.78% | 75.26% | 29.62% | 3.13% | 67.25% |
| Formed mass | 79.04% | 89.32% | 78.65% | 40.23% | 3.84% | 55.92% |

Both original straight controls gave 768 straight choices out of 768
for each stellar prescription. With the midpoint line, absent from
the training library, one formed-mass straight trial was called NFW.
This tests exactly straight curves at the sampled radii. Real galaxies
can have smooth curvature even without a local feature. A model-specific
template can also correlate with its own underlying slope. The two
line options do not represent arbitrary smooth trends. These numbers
cannot justify opening test velocities or selecting a law of gravity.
