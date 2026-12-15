# Sensitivity to the candidate age grid

Grammar 1757231 used a915d237. For each centre, weighting and force law, average adjacent noiseless velocity coefficients before applying log-C1 contrasts. Keep all twelve original epochs from 10 to 120 Myr and add the eleven midpoints. All 35 and 85 Myr noisy injections stay out of calibration. No new gas evolution or noise realization enters the test.

The [original 10 Myr analysis](../ddo133_c1m3_1757210/README.md) fixes the covariance, calibration and acceptance thresholds for each score. The code checks that neither minimum distance increases when the midpoints are added. Both summary and fold files for the original libraries match exactly. In mid_base and mid_expanded the transition columns compare to the corresponding original grid. The remaining rows use base as their reference.

The following comparison uses full C1 and both third-harmonic components at all six radii, including both fitted quadrupoles and the spherical halo. Each entry represents 576 correlated placements from one synthetic experiment.

| Age (Myr) | Input | Grid (Myr) | Correct only | Wrong only | Both | Neither |
|---|---|---:|---:|---:|---:|---:|
| 35 | QUMOND | 10 | 201 | 0 | 0 | 375 |
| 35 | QUMOND | 5 | 486 | 0 | 0 | 90 |
| 35 | Spherical | 10 | 431 | 0 | 69 | 76 |
| 35 | Spherical | 5 | 429 | 1 | 72 | 74 |
| 35 | One zone | 10 | 428 | 1 | 2 | 145 |
| 35 | One zone | 5 | 499 | 0 | 5 | 72 |
| 35 | Four zones | 10 | 428 | 1 | 9 | 138 |
| 35 | Four zones | 5 | 471 | 2 | 30 | 73 |
| 85 | QUMOND | 10 | 456 | 1 | 1 | 118 |
| 85 | QUMOND | 5 | 494 | 1 | 1 | 80 |
| 85 | Spherical | 10 | 504 | 0 | 0 | 72 |
| 85 | Spherical | 5 | 504 | 0 | 0 | 72 |
| 85 | One zone | 10 | 495 | 0 | 0 | 81 |
| 85 | One zone | 5 | 500 | 0 | 0 | 76 |
| 85 | Four zones | 10 | 487 | 1 | 5 | 83 |
| 85 | Four zones | 5 | 491 | 1 | 6 | 78 |

Full C1 with the third harmonic passes 7 of 8 cells on the expanded midpoint grid, compared with 3 of 8 on the original grid. The 35 Myr spherical case misses 461 unique correct by 32 placements. The third harmonic alone passes five cells, bends with the third harmonic pass three and bends alone pass none on the expanded midpoint grid. This test cannot assign the gain to local structure.

The two injection times are exactly at midpoints. The interpolation experiment was motivated by the earlier rejections. A prospective check needs fresh off-grid ages and different halo profiles. Withhold the four-zone template and the 85 Myr four-zone inputs yield 103 correct, 7 wrong and 466 rejected by both on the finer grid. Temporal interpolation cannot compensate for missing halo shapes. No independent galaxy has been tested here.

[Results](products/summary.csv) · [Folds](products/folds.csv)
