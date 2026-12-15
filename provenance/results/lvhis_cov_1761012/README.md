# Blank values and radial contrast correlations

Grammar 1761012 at 2ce47f03 used the [same maps](../lvhis_outer_inputs/README.md) and reproduced both [previous tables](../lvhis_outer_1760979/README.md) byte for byte. Read the primary arrays as big-endian floating point values at the HDU data offsets. All agree with the FITS reader, including missing pixels. With unit scale and zero offset the header value BLANK = −1 cannot satisfy the finite positive cut. Explicitly excluding that value leaves the full positive mask unchanged. No spectra or observed velocities enter.

## Illustrative covariance

For each triple average the 22 integrated-intensity samples per ring. Subtract the mean of the two adjacent ring averages from the central one. Combine weights of repeated visits to each pixel before propagating the covariance. Compare independent unit-variance pixels with white noise convolved by an elliptical Gaussian beam. The latter has correlation exp(−2 ln(2) d²), with displacement components in units of the respective full widths at half maximum along the beam axes. Use the sky coordinates of sampled pixel centres.

For the resulting contrast correlation matrix R report (tr R)² / tr(R²). This participation ratio equals the number of triples for uncorrelated contrasts and one for perfectly correlated contrasts. It quantifies redundancy under two assumed noise models. It cannot estimate the actual velocity covariance, the number of independent galaxies or significance of a gravity test.

## Results

No pixel equals −1 on any of the four maps. In NGC 3621 the background includes zeros. All three other maps include nonfinite pixels. The [audit](audit.csv) records the smallest sampled positive intensity and number of distinct pixels. These results address the header warning only. They do not establish completeness or reliable fluxes.

| Galaxy | Triples | Independent pixel model | Gaussian beam model |
|---|---:|---:|---:|
| Circinus | 55 | 29.63 | 5.24 |
| ESO 215-G?009 | 8 | 5.54 | 2.78 |
| NGC 3621 | 5 | 5.00 | 1.41 |
| IC 4662 | 1 | 1.00 | 1.00 |

Retain galaxy-level splits for validation. Never promote individual overlapping triples to independent test cases. The initial submission 1760997 stopped before analysis on an incorrect runner path. Verify artifacts.sha256 with the decompressed summary and the identical rings.csv and screen.csv from ../lvhis_outer_1760979.
