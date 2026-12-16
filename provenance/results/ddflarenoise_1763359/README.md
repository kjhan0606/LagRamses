# DDO 154 slope recovery when gas thickness varies with radius

Grammar 1763359 at 5846b456. Hold each [fitted halo](../ddcap_1763240/README.md) fixed. Subtract the original Newtonian squared disc speed from the original halo-plus-disc squared speed and verify that the remaining spherical component is positive with increasing enclosed mass. Add the [new Newtonian disc](../ddflare_1763313/README.md) in squared speed for each geometry. Use the independently solved QUMOND field for the same disc. The original gas height and energy ceiling label parent halos only. No new energy ceiling is enforced after the disc changes.

For both gravity laws the constant disc has the same mean absolute height as the flaring disc. Project the synthetic H I channel moments using the emitting radius to assign the vertical kernel. Match all noiseless QUMOND ring speeds from [the projection check](../ddflareproj_1763342/README.md) and verify the compressed normal equations against direct fits. Retain the common dispersion and pressure term. There are no new observed rotation curve fits.

The [experiment](../../tools/ddflarenoise.py) uses 8192 Gaussian realizations per class and spectral wing. Estimate covariance from the same pilot sidebands. Pair draws across geometries and templates within a gravity class. The classes and wings have independent draws. Use the [previous slope statistic](../ddslope_1762673/README.md) and train the decision on one wing, then test with noise calibrated on the other. The mass and halo label are known. Compare matched constant and matched flaring templates with using constant templates to classify flaring discs.

Each [summary](summary.csv) row has 72 settings, combining two spectral windows, three channel block lengths, two wing assignments, three stellar masses and two parent halo heights. Require at least 80 percent correct and at most 5 percent incorrect for each class, including abstentions in the denominator. Lost and gained compare the two matched decisions setting by setting. The [cases](cases.csv) share draws and one galaxy. The two reductions come from the same observation.

## Passing settings out of 72

| Parent ceiling | Weighting | Constant | Flaring | Constant rule on flaring data |
| --- | --- | ---: | ---: | ---: |
| 1% | Natural | 48 | 45 | 33 |
| 1% | Robust | 46 | 38 | 14 |
| 3% | Natural | 31 | 16 | 0 |
| 3% | Robust | 22 | 8 | 0 |
| 5% | Natural | 15 | 5 | 0 |
| 5% | Robust | 7 | 0 | 0 |
| 10% | Natural | 3 | 0 | 0 |
| 10% | Robust | 0 | 0 | 0 |
| 20% | Either | 0 | 0 | 0 |

In this paired experiment all matched flaring passes are also constant passes. For the 3 percent parent set, even the 16 natural and eight robust successes with matched flaring templates disappear under the constant decision rule. These outcomes combine changes to the field and line-of-sight projection. They quantify sensitivity to a single assumed profile. A pressure response, vertical velocity gradients, fitting halos afresh or uncertain disc parameters could change the result. Failure of the criterion can reflect abstention or excessive errors and cannot select a theory. The fixed spherical halos do not sample the cosmological abundance of such profiles.

Verify with `sha256sum -c artifacts.sha256`.
