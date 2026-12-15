# L7 acceleration residuals against a 512³ periodic reference

Grammar 1756000 ran 63417f4. We froze each [L7 density](../qumond_liveseven_1755941/README.md)
and copied the 128³ representation onto finer uniform grids without
introducing new structure. The eight subcube means at 256³ agree
with [the earlier integration](../qumond_sevencheck_1755981/README.md).
All percentages retain the original L5 source's 256³ RMS normalization
at each epoch. Only the comparison field changes.

| Step | Error vs 256³ | Error vs 512³ | 128³ to 256³ | 256³ to 512³ |
|---|---:|---:|---:|---:|
| Initial | 0.899% | 1.129% | 0.896% | 0.230% |
| 3 | 0.895% | 1.124% | 0.892% | 0.229% |
| 8 | 0.899% | 1.130% | 0.895% | 0.231% |

The reference change decreases by a factor of about 3.9. The compiled
L7 deviation grows as the reference is refined. The bulk discrepancy
stays below 0.029%, so the remaining error is predominantly differential.
This synthetic test does not demonstrate one percent accuracy or a
converged cosmological rotation curve. Uniform refinement here does
not resolve additional physical structure in the original mass field.

[Norms](rms.csv) · [Direct vectors](vectors.csv)
