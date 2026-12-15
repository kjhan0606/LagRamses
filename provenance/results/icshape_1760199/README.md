# Can H I morphology constrain the IC 5152 response time?

Grammar array 1760188 at 3802b675 replayed the [twelve prescribed histories](../icgas_1760152/README.md). Every saved velocity statistic and conservation check matches the earlier run byte for byte. The [observer](../../tools/icshape.py) reads only integrated H I brightness, the source maps and the earlier model outputs. The same H I map supplies the gas gravity and initial radial profile. This is a consistency check within one galaxy. Neither the held zones nor the two centres provide independent data.

Use 64 angular positions on each of the six rings. Select positive pixels belonging to the previously identified central H I component. Convolve the predicted tracer density with the measured elliptical Gaussian at the actual pixel centres. The integration includes the polar area factor. It omits emission outside the simulated annulus and retains the full Gaussian normalization. Fit a constant and the sine and cosine coefficients of modes one through four jointly. Normalize the eight coefficients on each ring by its fitted mean.

The error is the Euclidean norm of the differences between simulated and observed normalized coefficients divided by the corresponding norm for the initial axisymmetric map seen through the beam. Values below one mean improved morphology. The reference map contains the beam and pixel effects. Equal weights measure geometric agreement. They do not provide a noise likelihood. All ages measure time from the imposed start of forcing.

[The analysis](../../tools/icshape_report.py) chooses among 10, 20, 30, 40, 50 and 60 Myr by minimizing the brightness error. A second calculation holds out the two radii in one radial zone, chooses the age on the remaining four and tests the chosen age in the omitted pair. The zones are 88 and 104, 168 and 184, 248 and 264 arcsec. Pool squared errors from all three omitted zones before taking the normalized square root. The shared beam and common force calculation limit interpretation.

## Results through 60 Myr

[Grammar 1760199](icshape_report_1760199/summary.txt) summarizes the full [age selections](icshape_report_1760199/ages.csv) and [withheld zones](icshape_report_1760199/folds.csv). Median ratios across twelve related scenarios are shown below.

| Modes | Law | In-sample minimum error | Held-zone error | Held-zone pooled improvement count |
|---|---|---:|---:|---:|
| 1 to 4 | QUMOND | 0.948 | 1.018 | 2/12 |
| 1 to 4 | Baryons + NFW | 0.978 | 1.005 | 2/12 |
| 1 and 3 | QUMOND | 0.833 | 0.872 | 12/12 |
| 1 and 3 | Baryons + NFW | 0.959 | 0.962 | 11/12 |
| 2 and 4 | QUMOND | 0.953 | 1.016 | 2/12 |
| 2 and 4 | Baryons + NFW | 0.977 | 1.015 | 2/12 |

Every full-ring odd-mode fit chooses 60 Myr for both models. A minimum on the final time sample cannot identify the age. Extend all histories to 120 Myr, preserving the 60 Myr measurements and the same selection rule. Treat that extension as exploratory. In all three mode groups, the convex hulls of the simulated two-bend velocities at the chosen ages intersect. The apparent improvement for the odd modes does not yield an independent gravity test.

Each numbered array directory has its own hashes and corresponds to the earlier gas run 1760140 plus the array index. Verify locally with sha256sum -c artifacts.sha256 within each directory.
