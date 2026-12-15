# QUMOND classification with uncertain halo rotation

Grammar 1759212 at 639b7871 combined the [off-grid injections](../ngc1744_offset_1759196/README.md), [reference halos](../ngc1744_inertial_1759139/README.md) and [QUMOND reference](../ngc1744_memory_1759145/README.md). Use only synthetic velocity coefficients at 60 Myr with 96 nominal steps per 10 Myr. No measured velocity was opened.

For each omitted stellar map, the QUMOND library has three templates. Each halo rotation rate has 72 templates from the other three stellar maps, three contrasts and eight orientations. The test angles and contrasts never enter the library. The [classifier](../../tools/ngc1744_rates.py) compares uniform mixtures within each law with equal class priors. It always chooses one law. For each QUMOND injection use the same assumed halo family as for the paired halo injections. The known-rate comparison gives the classifier the injected rate. The mixture averages likelihoods at the three rates. The two restricted libraries assume either zero or 10 km s⁻¹ kpc⁻¹.

Noise has standard deviation sigma in each of ln C1, C3/C1 and S3/C1. Each channel has exponential ring correlation with adjacent coefficient rho, independently of the other channels. Apply the full covariance to the four overlapping bends as in the [previous comparison](../ngc1744_increment_1759104/README.md). Reuse the same 4,096 Gaussian draws per injection across decisions and noise settings. These are hypothetical error models. Balanced accuracy gives equal weight to each law. The weakest halo score at a fixed rate takes the minimum over 16 angle and amplitude combinations after averaging over stellar maps. The all-rate row averages these minima.

## Results at sigma = 0.01

| Assumed rate | Third only, independent rings | Add bends | Third only, adjacent correlation 0.368 | Add bends |
|---|---:|---:|---:|---:|
| Known | 94.23% | 95.32% | 93.58% | 94.81% |
| Mixture | 93.50% | 94.70% | 93.32% | 94.66% |
| Stationary | 96.45% | 96.98% | 94.79% | 95.68% |
| Corotating | 92.69% | 94.08% | 92.52% | 94.00% |

With independent rings the mixture scores 92.52% on QUMOND and 96.87% on halos after adding bends. Its average of the three weakest halo scores is 79.18%. Restricting the model to stationary halos improves the mean in this test but reduces the weakest score to 76.49%. A restricted family can score well because the omitted stellar reconstruction changes the template mismatch.

Reducing sigma from 0.01 to 0.005 drops the mixture's joint QUMOND recovery from 90% or more to 86.93% for independent rings. Case B alone falls from 3,236 to 1,963 correct out of 4,096. Cases A, C and D each exceed 4,090 correct at the smaller noise. These maps are related reconstructions of one galaxy. Synthetic discrimination depends on model coverage, assumed errors and the imposed gas history. It cannot be identified with a probability of selecting the correct cosmology in a survey.

[Summary by rate](products/summary.csv) · [Counts by injection](products/decisions.csv)
