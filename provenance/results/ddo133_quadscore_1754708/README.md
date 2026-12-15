# Can missing halo shapes produce a false QUMOND label?

Grammar 1754708 used ecac726 and [paired spectral injections](../ddo133_quadnoise_1754679/). The two candidate sets allow both centres and all twelve template ages. The first includes QUMOND and the spherical halo. The expanded set also admits one-zone and four-zone halo quadrupoles. All estimates use the fitted third harmonic at six radii. Detrending removes a constant and a slope in log radius from both quadratures.

We set an acceptance radius for each family from the 60 Myr injections in three noise corners. For each allowed source and centre we take the 104th smallest distance to its own family among 108 placements. We use the largest such radius within the family on the remaining corner. All four folds reproduce the earlier spherical-only aggregate counts at 60 Myr. The test ages 35 and 85 Myr are absent from both templates and calibration. The same underlying trajectories still supply the neighbouring templates.

Each row below combines two centres, two correlated reductions and 144 overlapping noise positions per combination. The denominator of 576 is a count of synthetic trials. It does not support a binomial error estimate. Entries use the full harmonic. A unique QUMOND decision on a halo injection is a false positive.

| Injected halo | Age (Myr) | False QUMOND, spherical candidates | False QUMOND, expanded | Unique halo, expanded | Both, expanded | Neither, expanded |
|---|---:|---:|---:|---:|---:|---:|
| One zone | 35 | 70 | 2 | 473 | 68 | 33 |
| Four zones | 35 | 76 | 8 | 473 | 68 | 27 |
| One zone | 85 | 185 | 1 | 373 | 184 | 18 |
| Four zones | 85 | 214 | 1 | 342 | 224 | 9 |

With expanded candidates QUMOND injections yield 385 and 443 unique correct decisions at 35 and 85 Myr, with 3 and 5 false halo labels. Removing the broad radial trend makes the four-zone injections ambiguous in 517 and 569 cases. Claims about gravity from the observed galaxy require additional checks on the assumed pattern motion, evolving brightness, geometry and unrepresented halo shapes. No observed galaxy velocities were used.

[Figure](products/age_test.pdf) · [Summary](products/summary.csv) · [Individual settings](products/scores.csv) · [Corners](products/corners.csv) · [Thresholds](products/limits.csv)
