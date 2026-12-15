# Paired decisions after omitting a stellar reconstruction and a halo variant

Grammar 1759114 at a1fe4891 used the same [NGC 1744 forecasts](../ngc1744_increment_1759104/README.md) and dimensionless channels. [The code](../../tools/ngc1744_omitted.py) checks the whitened distances against all corresponding third and bend scores. No observed velocity enters.

For each of four stellar reconstructions omit it from both classes. Also omit one halo variant across all remaining reconstructions. For the held stellar map inject either QUMOND or that omitted halo. The classifier compares equal-prior Gaussian mixtures with three QUMOND templates and fifteen halo templates, weighted uniformly within each class. It must choose one class. The two decisions use identical third-harmonic noise, with the second also using four overlapping bends. Each cell has 8,192 Gaussian draws, seed 1759104. Standardized draws are reused across noise settings, scores and histories. The QUMOND noise for a given stellar case is reused across omitted halo variants.

Here sigma is the assumed standard deviation of each of ln C1, C3/C1 and S3/C1 before taking bends. The channels are independent in this forecast. Each channel has correlation rho per adjacent ring with exponential decay. The measurement covariance, potential cross-channel leakage and astrophysical scatter have not been inferred from data. The two histories use either the separately selected density fits or the same pattern and epoch as the QUMOND fit for both classes. This is exploratory. Equal template weights are a diagnostic convention, and the stellar maps and halo variants of one galaxy are correlated. No independent galaxy or cosmological halo population enters.

## Balanced accuracy

Each row below assumes sigma = 0.01. Average the correct fractions for QUMOND and halo injections with equal weights, then average over the 24 omissions. The rightmost column counts omissions where the inclusion of bends reduces balanced accuracy.

| History | Adjacent correlation | Third only | Third and bends | Change (percentage points) | Worse |
|---|---:|---:|---:|---:|---:|
| Separate | 0 | 83.57% | 84.61% | +1.04 | 3 |
| Common | 0 | 91.57% | 92.24% | +0.67 | 4 |
| Separate | 0.368 | 83.41% | 84.58% | +1.18 | 6 |
| Common | 0.368 | 89.74% | 90.66% | +0.92 | 5 |

Across all 12 noise and history settings the average change spans +0.43 to +1.56 percentage points. At least two omissions deteriorate in every setting. At sigma = 0.01, changing the treatment of the pattern speed and epoch shifts third-only accuracy by 6.33–8.00 percentage points. In this library history selection matters more than adding the four bends. This comparison cannot establish how much information bends supply in real galaxies. Preserve the blind velocity test and evaluate a wider, independently generated library before using bends as the main discriminator.

[Summary](summary.csv) · [Paired counts](decisions.csv)
