# Group 480 displacement response on the coarse grid

Grammar 1763009 at 69b7b002. Use the [one-fluid control](../g480_ic_1758457/README.md) on L8. The [forward test](../../tools/g480_symbol.py) first reproduces all seven previous [continuum-divergence errors](../g480_vratio_1762974/shells.csv). The measured quantity is minus the spectral divergence of the CDM-position displacement field. The denominator for the predicted gain is the density grid's total power in the same shell. The two RMS errors in [response.csv](response.csv) instead use the density and measured divergence norms respectively.

For dimensionless Cartesian wavenumber q in grid units, use G₄(q) = (8 sin q − sin 2q)/6 and L₄(q) = 4 sin²(q/2) [1 + sin²(q/2)/3]. These follow the fourth-order gradient in MUSIC src/poisson.cc and the 13-point Laplacian in src/fd_schemes.hh. The predicted spectral divergence is the input density times Σ q G₄ / Σ L₄. The prediction contains no fitted parameter and no division by the small high-frequency gradient. Controls substitute the continuum operators for either or both terms or use second-order differences throughout. This translation-invariant prediction omits the refined patches, hybrid correction and coarsening.

At mode radii 96 to below 128 the measured gain is 0.69276 and the fourth-order prediction is 0.69207. The continuum relative error against the measured divergence drops from 0.49373 to 0.05710 with both fourth-order symbols. The residual power ratio is 0.01337. The second-order pair yields 0.14134 in RMS, changing just the gradient gives 0.15527 and changing just the Laplacian gives 0.84091. At modes below 16, the initial error is already below 0.001 and the fourth-order approximation changes little.

This explains most of the one-fluid short-wave discrepancy. It does not validate the fine-level response, justify deconvolution or directly measure the two-fluid density error.

Verify with `sha256sum -c artifacts.sha256`.
