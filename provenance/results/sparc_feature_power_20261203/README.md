# Sample-size sensitivity for local acceleration contrasts

We use a single preselected radial triplet per galaxy from the [baryonic feature screen](../sparc_baryon_feature_screen_20261203/README.md). The triplets and rank order depend on the tabulated baryonic acceleration. We exclude the four manuscript pilot galaxies and ESO 444-G084, whose rotation curve has already been audited. Each of the three rings must have a positive quoted speed error and a fractional error at most 0.10. Eleven of the 38 remaining galaxies fail the error cut, leaving 27 in the planning pool. The velocity columns supply fractional errors for the linearized contrast variance. The preselection leaves measured velocity contrasts unused. The pool still requires independent checks of beams, geometry and noncircular motions. [SPARC rotation models](https://astroweb.case.edu/SPARC/) · [Baryonic preselection and caveats](../sparc_baryon_feature_screen_20261203/README.md)

## Statistical assumptions

The subsequent [sample overlap check](../rar_feature_sample_20261203/README.md) identified all 26 candidates left after the UGCA 442 audit in the earlier population RAR analysis. The 27-object power calculations describe the historical planning pool. External dwarf-galaxy coverage is tabulated in the overlap check.

For each contrast, the weights \(w_j\) subtract the line through the two endpoints in \(\log_{10}R\) from the middle value of \(\log_{10}(V^2/R)\). The median propagated diagonal error is 0.0500 dex. A conservative marginal-error sensitivity calculation sets the standard deviation to the linearized maximum over all valid within-galaxy radial correlations, \(\sum_j |2w_j\sigma_{V_j}/(V_j\ln 10)|\). The median of these maxima is 0.0815 dex. The sensitivity uses the published marginal errors. [Contrast and covariance derivation](../ddo154_feature_uncertainty_20261203/README.md)

We inject the same signed separation \(\Delta\) into each galaxy on a scale aligned with the predicted model difference. The amplitudes 0.02, 0.04, and 0.06 dex are hypotheses for study design. Prescribing the signs and amplitudes from independent model predictions remains part of the science test. We add illustrative Gaussian scatter \(s\) independently to each galaxy and a shared Gaussian offset of standard deviation \(\tau\) in aligned contrast. The shared term represents an error in the measured or predicted feature response common across targets. A coherent rescaling of the three velocities within any one galaxy cancels from its contrast. We assume known variances, hold the rank order fixed, and use a two-sided size-0.05 test. The weighted mean has variance
\[
\sigma_{\hat\Delta}^2=\left[\sum_{i=1}^{N}(\sigma_i^2+s^2)^{-1}\right]^{-1}+\tau^2.
\]
We evaluate the normal tails under the injected alternative and report the first prefix reaching 80% power. [Astra study design](../astra_topjournal_review_20261202/README.md)

## Forecast at 0.04 dex separation

The table fixes \(s=0.02\) dex. Each power uses all 27 eligible candidates. A dash indicates no prefix reaching 80%.

| Shared offset σ (dex) | Diagonal errors minimum N | Diagonal errors power | Maximum radial correlations minimum N | Maximum radial correlations power |
| ---: | ---: | ---: | ---: | ---: |
| 0.00 | 8 | 99.7% | 18 | 91.2% |
| 0.01 | 18 | 86.1% | — | 72.3% |
| 0.02 | — | 45.2% | — | 40.2% |

At a shared offset of 0.02 dex, the \(0.04\)-dex injection reaches a limiting power of 51.6% as the independent uncertainty tends to zero. At a 0.02-dex injected separation, even zero shared error gives 65.0% power in the 27-candidate diagonal case with \(s=0.02\) dex. The results quantify the precision and common-error calibration required for different assumed signals. The existing NGC 2403 model differences in this statistic are smaller than the faintest injection. The sensitivity grid omits measured gas-map covariance, beam attenuation, dispersions in physical predictions, and any unknown fixed bias. Resolving those terms requires end-to-end mock observations and predictions on individual targets. [All conditions](summary.json) · [NGC 2403 pilot](../ngc2403_external_halo_1324385/README.md#local-acceleration-contrasts) · [Ko et al. mock observations](https://doi.org/10.1093/mnras/staf2004)

The [forecast code](../../tools/sparc_feature_power.py) reads the checksummed SPARC rotation-model archive. The original rank list reproduced byte for byte. Tests verified the power calculation by explicit Gaussian sampling of heterogeneous errors with a shared offset and by direct inversion of the resulting covariance matrix.

~~~sh
python provenance/tools/sparc_feature_power.py \
    /home/kjhan/BackUP/rar/data/sparc/Rotmod_LTG_official.zip NEW_SUMMARY.json
~~~
