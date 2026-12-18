# Site comparisons with shorter time steps in both models

Grammar 1776066 compares the gas contrast change from z = 99 to
a = 0.02000715729523 with a one-cell Gaussian smoothing width.
We keep the same comoving sites for both time samplings of each model.
The two right columns give the rms of the change caused by modifying
the time sampling divided by the rms gap between the two finer runs.

| Site selection | Sites | Opposite signs for all four pairings | QUMOND | LCDM |
|---|---:|---:|---:|---:|
| QUMOND peaks | 54 | 23 | 3.25e−7 | 0.00511 |
| LCDM peaks | 13610 | 6635 | 1.50e−7 | 0.00476 |
| Random | 8192 | 3730 | 3.83e−7 | 0.00521 |

The absolute model gap exceeds the sum of the two measured time-step
changes at 53, 13610 and 8161 sites respectively. The samples can
overlap. Each model starts with its own density contrast. Opposite
changes in fixed cells do not imply opposite collapse of matched haloes.
See the [Fourier bands](../peak_parent_spectra_1776067/) and the
[exchange of the gas fields](../peak_fixed_source_1776481/).
