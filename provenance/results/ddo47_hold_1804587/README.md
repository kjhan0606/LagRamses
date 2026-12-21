# Can a halo rejection threshold transfer between DDO 47 noise regions?

Grammar job 1804587 analysed the [seven-ring mock spectra](../ddo47_ringmock_1804580/README.md). Each test holds one disjoint sky corner aside. The other three supply noisy injections of the fixed cored halo. We estimate the seven-ring covariance from their pooled curves, including between-corner mean differences, and mix ten percent of the diagonal into the estimate. The direction of the score is the whitened difference between the two noiseless beam-smeared curves. We measure each noisy curve relative to the noiseless halo. For the shape-only statistic, projection removes a constant additive offset in projected rotation speed across the seven rings. The score never subtracts paired noisy curves.

We set the rejection threshold to the largest upper fifth-percent tail cutoff from the three training corners. On each calibration corner at most 3 of 72 halo placements exceed it. Held-out results below are counts out of 72 per corner, ordered as in the [output](holdout.csv).

| Imaging weight | Offset treatment | Halo rejected when halo injected | Halo rejected when QUMOND injected |
|---|---|---|---|
| Robust | Fixed | 4, 6, 3, 0 | 35, 45, 24, 4 |
| Natural | Fixed | 36, 0, 0, 0 | 66, 42, 24, 0 |
| Robust | Free | 12, 1, 0, 1 | 36, 11, 7, 8 |
| Natural | Free | 36, 0, 0, 0 | 66, 11, 4, 6 |

The cutoff does not control false rejections at five percent across all four held-out regions for either imaging weight. The largest apparent QUMOND recovery for natural weighting occurs in the same corner that rejects half the halo injections. Placements overlap within corners. The counts neither estimate independent-trial probabilities nor exclude the broader halo family. Resolved H I velocities stayed withheld.
