# Time refinement of the full-spectrum density change

Grammar 1779586 (2563a45d) checked the original-sign 256³ QUMOND runs
1774530 and 1776009. The executable and input fields match. The timestep
halves from 0.0425 to 0.02125 and both runs reach a = 0.020007157295234.
For each field we subtract its initial density contrast. The relative
change divides the norm of the difference by the coarse-time norm.
All eight previous [sub-band measurements](../peak_parent_spectra_1776067/)
are reproduced before grouping them into the six bands used in the
[long-mode analysis](../peak_growth_bands_1779486/).

| Fourier mode | Relative change (%) |
|---|---:|
| 4–8 | 0.000342 |
| 8–16 | 0.000540 |
| 16–32 | 0.001186 |
| 32–64 | 0.003166 |
| 64–96 | 0.006359 |
| 96–112 | 0.008246 |
| All, without smoothing | 0.000861 |

The last interval includes mode 112. The score columns are empty because
this run uses only the two full spectra. Job 1779590 will use the same
long-only prediction against both reference fields after the original
sign replay and its spectral checks. Neither comparison tests temporal
convergence of the long-only evolution or spatial convergence.
