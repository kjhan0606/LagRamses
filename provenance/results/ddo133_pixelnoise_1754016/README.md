# Correlated harmonic errors in DDO 133

Grammar 1754016 completed on revision 76978ef. We kept the six rings, twofold forcing, weak-response selection, beam transfer and potential limits of the [independent-error forecast](../ddo133_bounded_1753977/README.md). We assumed independent velocity perturbations of equal variance on positive pixels of the robust H I intensity map. Each restoring beam weights those pixels by flux and normalizes locally. Fourier analysis at 256 azimuths per ring gives a linear map T from pixel velocities to 24 line-of-sight coefficients. We converted T Tᵀ to a correlation matrix C by normalizing both axes to unit marginal deviation. The assumed covariance is σ² C. This preserves the same marginal σ as the independent comparison. The products store C and the original row norms for each geometry and beam.

We whitened the signal and nuisance columns together before removing the twelve first-harmonic coefficients and four boundary terms. The resulting distance metric agreed with an independent generalized least squares Schur complement. We refit the bounded halo perturbations in this metric and replayed the inferred fields. The largest reported distance bracket was 2.70 × 10⁻¹³ km/s. Peak absolute off-diagonal correlations ranged from 0.465 to 0.477 for robust and 0.748 to 0.756 for natural weighting.

The table gives the median largest marginal coefficient error in km/s for 90% correct classification of two fixed predictions under equal priors and Gaussian errors. Counts show pairs reaching this criterion at σ = 0.2 km/s out of 1602 per row.

| Beam | Halo | Independent | Correlated | Independent count | Correlated count |
|---|---|---:|---:|---:|---:|
| Robust | NFW | 0.146 | 0.134 | 157 | 58 |
| Robust | DC14 | 0.159 | 0.141 | 251 | 93 |
| Natural | NFW | 0.131 | 0.124 | 63 | 20 |
| Natural | DC14 | 0.146 | 0.126 | 220 | 27 |

No bounded pair reaches 90% at 0.5 km/s. These repeated settings for one galaxy do not estimate population probabilities. The natural beam matrix has condition number 273–315, so its small eigenvalues may be sensitive to additional noise sources. The robust intensity image already includes beam smoothing. The experiment models shared emitter errors conditional on that tracer, without estimating channel noise, gas pressure, warp errors or measured velocity covariance. An empirical test requires a separate calibration of the spectral cube and velocity extraction procedure. The [fourfold experiment](../ddo133_fourcheck_1754012/README.md) uses a different response and sample.

[Diagnostics](analysis.log) · [Pair fits](products/sensitivity.csv) · [Noise operator](../../tools/ddo133_pixelnoise.py)
