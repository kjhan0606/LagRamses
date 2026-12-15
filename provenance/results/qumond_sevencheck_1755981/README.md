# L7 QUMOND force test on the stellar apertures

Grammar 1755981 ran 35d767f on the [L7 evolution](../qumond_liveseven_1755941/README.md).
The initial density agrees exactly with the L6 field after piecewise
expansion to 128³. The eight time intervals and expansion factors
match. Gas, stars, black hole and radiated mass drift by at most
2.18e-14 in code mass. The first black hole appears at step five
(one based), compared with six at L6 and three in both L5 tests.
Birth timing has not converged.

Each reference uses its own realized source and the same eight
subcubes and normalization as the [L6 comparison](../qumond_livebulk_1755911/README.md).
The last column compares direct L7 references at 128³ and 256³.

| Step | L6 error | L7 error | Reference shift |
|---|---:|---:|---:|
| Initial | 4.081% | 0.899% | 0.896% |
| 3 | 4.063% | 0.895% | 0.892% |
| 8 | 4.078% | 0.899% | 0.895% |

The L7 discrepancy is similar to the reference change. The 256³
comparison cannot establish subpercent accuracy relative to the
continuum. The direct fields from the two evolved sources differ
by 1.096% at step eight. Neither trajectory is a galaxy prediction.

[Diagnostics](rms.csv) · [Vectors](vectors.csv) · [Counts](summary.txt)
