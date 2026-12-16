# Separating stellar mass and gas thickness in the DDO 154 pilot

Grammar 1763262 at 2ebcfaa3. Reuse the [work-limited halo fits](../ddcap_1763240/README.md) and the [same channel simulations](../ddcappower_1763253/README.md). The [analysis](../../tools/ddpartial.py) requires an exact replay of all 2160 original results, including both class error rates and both correct rates. The 2160 additional [rows](cases.csv) use identical test draws and change only the training mixture.

* Matched uses the correct stellar mass and gas scale height.
* Mass known pools the two heights at the true stellar mass.
* Height known pools the three stellar normalizations at the true height.
* Pooled mixes all six discs.

Mixing weights are equal within each gravity class. A known mass selects both a disc field and the corresponding halo fit based on that mass. Conditioning on mass therefore also narrows the halo model. Each statistic and energy ceiling has 72 correlated settings from one galaxy. Train on one spectral wing and test on draws using covariance from the other. Both true classes must yield at least 80 percent correct and at most 5 percent wrong. Abstentions remain in the denominator.

The [summary](summary.csv) lists overlapping failure counts for recovery and wrong decisions. The [pair counts](paired.csv) report joint and exclusive successes of the two partial-information procedures for identical settings. The [disc breakdown](groups.csv) gives counts out of twelve for each individual mass and height.

## Slope decisions out of 72 settings

| Ceiling | Neither known | Mass known | Height known | Both known |
| --- | ---: | ---: | ---: | ---: |
| 1% | 44 | 33 | 46 | 48 |
| 3% | 0 | 14 | 24 | 28 |
| 5% | 0 | 5 | 9 | 21 |
| 10% | 0 | 0 | 0 | 14 |
| 20% | 0 | 0 | 0 | 10 |

At 3 and 5 percent all slope successes with mass known also pass with height known. Height alone adds ten and four successes respectively. Every partial success at these two ceilings occurs at 0.2 kpc with either the Zhang or KINGFISH mass. At 3 percent with known height, each of those discs passes twelve of twelve settings. At 5 percent they pass eight and one respectively. This pattern does not generalize to 0.65 kpc or the SPARC mass.

The median of the weaker class recovery at 3 percent is 71.5 percent with mass known and 52.4 percent with height known. The error limit fails in 44 and 24 settings respectively. At 5 percent the corresponding medians are 51.0 and 31.5 percent. Thus more passes under height conditioning coexist with lower median recovery. Thresholds are recalibrated on each training mixture. Extra information need not improve every decision made by this classifier.

Before assigning an observational priority, test finite uncertainty on the actual thickness and stellar mass. Exact conditioning and a two-height mixture are idealizations. No gravity preference or population success rate follows from this pilot.

Verify with `sha256sum -c artifacts.sha256`.
