# DDO 52 — how much of the halo contrast survives a scalar RAR control?

Grammar 1753776 at 5225596 reproduced the [control](controls.csv) and [halo partition](partition.csv) tables from 1753773 byte for byte and added a [uniform reference](reference.csv). All checksums passed. This is a post-score diagnostic using predicted forces only. The two H I reductions share the same galaxy and stellar map.

For the three fixed rings at 36, 72 and 108 arcsec, let B be the central log acceleration minus the log-radius interpolation of the endpoints. Write b for the ring median inward Newtonian baryon acceleration divided by a0 = 1.2e−10 m/s². Use the same b for both scalar controls. The empirical relation E uses b / (1 − exp(−√b)), and the spherical simple-function control S uses (b + √(b² + 4b))/2. Q uses the separately solved three-dimensional QUMOND field. H includes the baryons and the assigned halo. The differences below are in B, in dex.

At 0.25 kpc across four AMR footprints, Q − E spans −0.01840 to −0.01802 for natural weighting and −0.01698 to −0.01644 for robust weighting. The largest absolute S − E is 0.000031. In the identity Q − H = (Q − E) + (E − H), both terms are negative for every one of the 144 paired settings. E − H spans −0.03530 to −0.02549 for NFW and −0.06569 to −0.02693 for DC14. The empirical relation thus accounts for part of the halo separation.

| Cell width (kpc) | Uniform Q − E, natural | Uniform Q − E, robust |
|---|---:|---:|
| 0.50 | −0.01815 | −0.01600 |
| 0.25 | −0.02101 | −0.01729 |
| 0.125 | −0.02297 | −0.02671 |

The [archived uniform reference](../ddo52_force_grid_1630196/README.md) uses a different stencil and 64 azimuths versus 128 in the [adaptive reconstruction](../ddo52_amr_gap_1753713/README.md). The map ordering reverses at the finest spacing. These checks support a consistent sign only. Q − S includes field geometry, vector projection, ring reduction and numerical effects. It cannot isolate a single physical mechanism. The [observational uncertainty](../ddo52_score_1662465/README.md) of 0.10105 dex under independent speed errors exceeds these differences. No new measurement or observational preference follows.

The separate 0.125 kpc adaptive comparison is queued as 1753777 after 1753760. The 0.125 kpc row above comes exclusively from the prior uniform calculation.
