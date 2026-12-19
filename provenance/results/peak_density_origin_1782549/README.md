# Origin of the density contrast at z = 99

Grammar 1782549 reproduced the density ratios and correlations of the
[registered cube](../peak_ic_overlap_1782509/) using its two actual L14
GRAFIC files and 32³ blocks of side 24.414 comoving kpc/h. The analysis
regenerated the parent noise exactly, checked both signed transfer tables
and MUSIC normalizations, and evaluated the long waves at the original
site before the coordinate shift. Each Fourier phase is averaged over
four fine cells per axis. No amplitude, translation or tilt was fitted to
the target. We apply identical projections to the prediction and data.

| GR seed | Centered standard deviation | After removing linear gradients | Relative rounding bound, centered | Bound after gradient removal |
|---|---:|---:|---:|---:|
| Baryons only | 1.49907e−5 | 3.89655e−7 | 1.9415e−6 | 7.4691e−5 |
| LCDM gas | 0.068297 | 0.065404 | 6.1337e−8 | 6.4050e−8 |

Each bound uses half the larger adjacent float32 spacing before block
averaging. Orthogonal projection cannot increase the error norm. The
bounds cover final rounding to nearest only.

| Shortest wavelength in Mpc/h | Baryon-only centered error | Baryon-only residual error | LCDM centered error |
|---:|---:|---:|---:|
| 12.5 | 0.001259 | 0.009433 | 0.999504 |
| 3.125 | 0.000248 | 0.007006 | 1.002907 |
| 1.5625 | 0.000305 | 0.007381 | 0.981646 |

Errors are difference norms divided by the corresponding measured norm.
The long waves reproduce most of the very small baryon-only variation.
LCDM requires shorter waves. At k from 4.02 to 32 h/Mpc the archived
tables give unwindowed linear density rms 4.46e−9 and 0.0491 respectively.
These continuum band integrals describe the input spectra, not the
variance in this selected cube. The reconstruction uses only the parent
noise and cannot verify the high-frequency zoom realization.

The suppression is present in the assumed baryon-only GR seed before
QUMOND takes over. Neither this result nor the residual ranks establish
what a relativistic MOND seed would predict. Keep the original paired
evolution and the identical-baryon force comparison distinct.
