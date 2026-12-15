# Off-grid test of the DDO 133 velocity classifier

Grammar 1757267 at 80acbce0 first recovered the [earlier midpoint experiment](../ddo133_c1mid_1757231/README.md) byte for byte in both summary and fold tables. Calibration, covariance and the candidate grid use only the original archive. The two new shapes and two test epochs enter only through the [held noisy coefficients](../ddo133_offgrid_1757261/README.md).

Full C1 plus the third harmonic on the expanded 5 Myr candidate grid gives these counts. Each row reuses the same 576 correlated combinations of centre, beam and noise placement. A pass requires at least 461 unique correct and at most 28 unique wrong. Both ambiguous and rejected cases count against recovery.

| Myr | Input | Correct only | Wrong only | Both | Neither | Pass |
|---|---|---:|---:|---:|---:|---|
| 32.5 | QUMOND | 469 | 0 | 3 | 104 | Yes |
| 32.5 | Sphere | 405 | 1 | 101 | 69 | No |
| 32.5 | Two zones | 475 | 1 | 10 | 90 | Yes |
| 32.5 | Twist | 7 | 0 | 0 | 569 | No |
| 87.5 | QUMOND | 494 | 1 | 1 | 80 | Yes |
| 87.5 | Sphere | 502 | 0 | 0 | 74 | Yes |
| 87.5 | Two zones | 424 | 1 | 7 | 144 | No |
| 87.5 | Twist | 0 | 0 | 0 | 576 | No |

Four of eight cells pass. The earlier seven of eight included different shapes and ages, so the change cannot be attributed to either factor alone. Within each new epoch the twist is rejected much more often than the sphere. For the twist at 32.5 Myr, the third harmonic alone recovers 378 cases and rejects 198. The joint fit requires a common candidate across harmonics and recalibrates the threshold for its dimension. Its low error count coexists with almost complete rejection of this unseen family.

Local C1 bends alone pass zero cells, the third harmonic passes three and their combination passes two. These data do not establish a transferable local discriminator. Keep observational velocities withheld. A matched-age test with the original shapes and an independently varied halo orientation would separate time sampling from template coverage. A live halo population is needed to estimate the frequency of these failures.

[All scores](products/summary.csv) · [Folds](products/folds.csv)
