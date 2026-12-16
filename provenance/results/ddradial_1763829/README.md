# DDO 154 recovery under a radial stellar profile change

Grammar 1763829 at 227ce570 completed in 3 min 27 s. The [channel experiment](../../tools/ddradial.py) reproduces all 1,080 prior [refit decisions and class rates](../ddflarerefit_1763428/README.md) before reporting [480 additional cases](cases.csv). Each gravity class uses the same draws across the two stellar shapes. The classes use independent draws. The [input curves](../ddbreak_1763822/README.md) share the Zhang stellar mass and a flaring gas disc. S and B denote the SPARC radial shape and the broken exponential. S here does not imply the original SPARC mass-to-light ratio of 0.5.

## Passed settings out of twelve

| Original ceiling | Imaging | S to S | B to B | S to B | B to S |
|---|---|---:|---:|---:|---:|
| 1% | Natural | 12 | 12 | 12 | 12 |
| 1% | Robust | 12 | 12 | 12 | 12 |
| 3% | Natural | 10 | 10 | 10 | 10 |
| 3% | Robust | 4 | 4 | 4 | 4 |
| 5% | Natural | 3 | 3 | 4 | 3 |
| 5% | Robust | 0 | 0 | 0 | 0 |
| 10% | Both separately | 0 | 0 | 0 | 0 |
| 20% | Both separately | 0 | 0 | 0 | 0 |

The [summary](summary.csv) groups the same two windows, three channel block lengths and two noise-wing splits as the [mass comparison](../ddanchor_1763782/README.md). Training and testing both use the original projected slope. Passing requires at least 80 percent correct and at most 5 percent wrong in each direction, with undecided trials retained. The two matched shapes yield equal pass counts. Equality of counts does not require identical rates or identical passing cases. The one-count increase for S to B at 5 percent provides no basis for choosing the training shape.

For this gas-rich pilot and these seven rings the count is more sensitive to the energy ceiling than to these two radial profiles at fixed mass. Stellar mass normalization remains an independent uncertainty. The result does not cover the inner disc, other gas geometries or a population of cosmological halos. No independent galaxy velocities entered the test.

Verify with `sha256sum -c artifacts.sha256`.
