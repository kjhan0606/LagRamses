# DDO 154 slope recovery when stellar mass is uncertain

Grammar 1763782 at c7c96082 used the [same mock experiment](../ddflarerefit_1763428/README.md). The [analysis](../../tools/ddanchor.py) requires exact reproduction of all 1,080 earlier refit rows and separately checks all 720 same-mass, same-geometry decisions. The projected slope, training rule, pressure profile and noise draws are unchanged. Independent galaxy velocities remain sealed.

The three [stellar mass choices](../ddjointmass_1763220/README.md) scale the same SPARC profile at the same distance. Each has its own baryonic field, QUMOND solution, halo mass prior, stellar binding contribution and supernova budget. [Core fits](../ddflarefit_1763421/README.md) approximate synthetic QUMOND velocities under each energy ceiling. Changing the mass choice therefore tests the whole prediction procedure. It cannot isolate a pure M/L error with all other quantities fixed.

In each geometry, image weighting and energy ceiling, the [transfer matrix](transfer.csv) has twelve settings per ordered pair of mass choices. These use two velocity windows, three channel block lengths and both noise-wing splits. A pass requires at least 80 percent correct and at most 5 percent wrong separately for each gravity class. The denominator includes undecided trials. Each class uses 8,192 noise draws per mass choice. Pooled training concatenates equal numbers from all three choices with shared noise. It imposes equal weights for a sensitivity test and does not estimate the probability of each stellar mass. The [2,880 cases](cases.csv) are correlated experiments on one pilot galaxy.

## Recovery with an outward flare

| Energy ceiling | Imaging | Same mass /36 | Changed mass /72 | Pooled /36 | Changed mass with excessive errors /72 |
|---|---|---:|---:|---:|---:|
| 1% | Natural | 23 | 41 | 24 | 26 |
| 1% | Robust | 22 | 23 | 20 | 31 |
| 3% | Natural | 13 | 7 | 0 | 37 |
| 3% | Robust | 4 | 2 | 0 | 36 |
| 5% | Natural | 3 | 0 | 0 | 45 |
| 5% | Robust | 0 | 0 | 0 | 42 |
| 10% | Natural | 0 | 0 | 0 | 60 |
| 10% | Robust | 0 | 0 | 0 | 60 |
| 20% | Natural | 0 | 0 | 0 | 60 |
| 20% | Robust | 0 | 0 | 0 | 59 |

At 5 percent, changing the stellar normalization raises the wrong-decision rate above 5 percent for at least one class in 45 natural and 42 robust settings. The remaining 27 and 30 settings satisfy the error ceiling but fall below the required recovery. For example, training on Zhang and testing on SPARC under natural weighting yields mean wrong rates of 37.7 percent for QUMOND and 29.8 percent for the fitted halo. Both exceed the allowed rate in all twelve settings. In contrast, training on KINGFISH and testing on Zhang gives mean correct rates of only 67.2 and 74.5 percent despite mean wrong rates under 3 percent.

The [summary](summary.csv) counts how many of the twelve window, block and wing combinations passed for every mass case in a given mode. This count is zero throughout both geometries, including the 1 percent ceiling. This exploratory robustness check leaves the original thresholds unchanged. Independent constraints on the stellar mass and its radial profile are needed before applying a common slope decision to an unseen galaxy. Failure of this statistic cannot select either gravity law.

Verify with `sha256sum -c artifacts.sha256`.
