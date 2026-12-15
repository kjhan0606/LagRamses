# Surface brightness and the DDO 133 harmonic noise budget

Grammar 1754028 reproduced the [paired sideband statistics](../ddo133_sidebands_1754024/README.md) byte for byte in noise.json. We used the positive parts of the matching [NRAO moment-zero images](https://things.cv.nrao.edu/littlethings/ddo133/HI/) at the S⁴G P3 centre, PA 20° and inclination 38.9°. This is the geometry of the [selected pressure tests](../ddo133_support_1754018/README.md). The median channel noise correlations between images exceed 0.81. The two reductions share information.

We translated paired sideband noise across a fixed tracer pattern. For each ring the design matrix contains a constant and the cosine and sine terms of orders 1, 3 and 5 multiplied by the local integrated intensity. We projected the noise onto the derivative of a unit-integral Gaussian profile with dispersion 8 km/s. We then solved for coefficient errors by least squares with that design. The design inverse reproduces each of the seven injected basis vectors. This tests a linearized common-centroid experiment with fixed brightness. The earlier uniform experiment used a different angular estimator.

| Weighting | Mean integrated brightness at 110″ → 165″ (Jy km/s per beam) | Median σ₃ high / low (km/s) | σ₃ at 165″ (km/s) |
|---|---|---|---|
| Natural | 0.188 → 0.069 | 0.078 / 0.079 | 0.122–0.138 |
| Robust | 0.085 → 0.026 | 0.115 / 0.118 | 0.205–0.214 |

The last column spans both phases and both sidebands. The median paired third-harmonic correlations are 0.750 and 0.765. In cov.npz the high_flux and low_flux arrays are 72 × 72 sample covariances in (km/s)². Order is natural then robust, cos1, sin1, cos3, sin3, cos5, sin5, then increasing radius within each term. The translated apertures overlap. The two sides are separate checks of sensitivity to the noise window.

These conditional uncertainties omit rotating line centres, spatially varying widths, primary-beam attenuation of the synthetic signal, and brightness uncertainty. The maps are primary-beam corrected. A comparison with gravity predictions needs the same flux-weighted estimator on the predicted signal, a test of covariance stability and a rotating spectral injection. Direct comparison of these medians with equal-error discrimination thresholds would mix estimators. No observed rotation speed enters.

[Diagnostics](analysis.log) · [Covariance](cov.npz) · [Analysis code](ddo133_sidebands.py)
