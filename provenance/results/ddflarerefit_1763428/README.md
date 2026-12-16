# DDO 154 two-way recovery with new halo fits for each gas profile

Grammar 1763428 at 25ee3980. The [paired simulation](../../tools/ddflarerefit.py) replays all 2160 [previous fixed-halo comparisons](../ddflarenoise_1763359/README.md) with identical class rates. Add the [refitted models](../ddflarefit_1763421/README.md) for the mean-height disc and the flaring disc, enforcing the same numerical energy ceilings in each. Both the QUMOND and halo fields use the relevant disc. Use identical test noise for corresponding geometries within each gravity class.

For each ceiling and image weighting the [summary](summary.csv) counts 36 settings from three stellar normalizations, two channel windows, three block lengths and two choices of training wing. Refitting removes the previous two parent-height labels. Counts out of 36 and 72 have different denominators and different halo populations. Matched decisions use the appropriate thickness law throughout. In the transfer test the decision is learned on constant-height models and applied to flaring models. Both the disc geometry and fitted halo may change in this test.

The [cases](cases.csv) use the projected slope, 8192 draws per class and the earlier 80 percent correct and 5 percent incorrect limits in each direction. Abstentions remain in the denominator. These are correlated tests of one axisymmetric galaxy with known stellar normalization, specified halo labels, fixed pressure and a single illustrative flare. A failed setting need not favour either law.

## Settings passing both directions out of 36

| Assumed energy ceiling | Natural constant | Natural flare | Natural transfer | Robust constant | Robust flare | Robust transfer |
|---|---:|---:|---:|---:|---:|---:|
| 1% | 24 | 23 | 17 | 23 | 22 | 7 |
| 3% | 15 | 13 | 0 | 12 | 4 | 0 |
| 5% | 7 | 3 | 0 | 4 | 0 | 0 |
| 10% | 2 | 0 | 0 | 0 | 0 | 0 |
| 20% | 0 | 0 | 0 | 0 | 0 | 0 |

At five percent all three surviving natural-weighted flaring cases use the Zhang normalization. No flaring case passes with the SPARC normalization at any tested ceiling. Transfer fails throughout the grid at three percent and above. These illustrative ceilings are not measurements of the energy coupled to dark matter. Recovery depends on independent constraints on disc structure and on which cores can form. Freeze the pilot here before testing independent velocities.

Verify the archived tables with `sha256sum -c artifacts.sha256`.
