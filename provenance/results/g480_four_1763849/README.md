# Four expansion steps for Group 480

Grammar 1763849 at b7f75445 verified the four run manifests, common initial header and SSP ledger, and reproduced the [three-step control](../g480_moments_1763748/README.md) byte for byte. The [eighth-step calculation](../g480_region_run_1763848/README.md) adds a fourth sample at the same expansion epochs.

At the last epoch the [marked mean](comparison.csv) falls by 0.795 K (1.15 percent) from quarter to eighth, while the marked standard deviation falls by 3.715 K (41.41 percent). The previous dispersion change was 7.465 K. Both absolute differences shrink. The relative dispersion change remains substantial. No continuum dispersion is inferred.

The [whole-box budget](offsets.csv) gives a final mean shift of −1.2767 K for this halving. Level 8 and refined pressure terms contribute −0.1250 and −0.0001 K, the thermal term −0.4571 K and the remainder −0.6945 K. The direct pressure terms account for 9.8 percent of the signed change. This partition of the box mean cannot explain the variance in the marked subset. Before longer evolution, resolve the marked temperature distribution and the contributions of its tails and refinement levels to the second moment. No late-time halo or feedback inference is justified.

Verify with `sha256sum -c artifacts.sha256`.
