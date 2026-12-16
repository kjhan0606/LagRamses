# Does a cap on halo work restore two-way recovery in DDO 154?

Grammar 1763253 at 514f1676. Use the [30 constrained fits](../ddcap_1763240/README.md) and the corresponding six synthetic QUMOND fields. Propagate all twelve input speeds through the [pilot channel simulation](../ddmock_1762644/README.md) at each mass, gas height and energy ceiling. The decision uses seven recovered rings and natural weighting. The [code](../../tools/ddcappower.py) checks exact reproducibility of 48 previous nominal slope trials against fixed NFW halos before writing results.

Train and test on different random realizations with noise covariance calibrated from opposite spectral wings. Matched training uses the true stellar normalization and gas height. Pooled training combines the three normalizations and two heights equally within each gravity class, keeping the ceiling fixed. These weights test robustness and do not represent a measured population distribution. The mixture includes the tested templates. Evaluate each test template separately. We use the linear discriminant, thresholds and projected log slope from the [slope study](../ddslope_1762673/README.md). Also test mean level plus slope and all seven log squared speeds.

The [cases](cases.csv) report 8192 test draws per class. A setting passes when both correct fractions reach 80 percent and both wrong fractions stay at or below 5 percent, counting abstentions in the denominator. For each feature, training method and energy ceiling, the [summary](summary.csv) covers 72 correlated settings from six discs, two windows, three channel block lengths and both training wings. Recovery is the weaker of the two correct rates within a setting. Shared QUMOND draws, the same noise data and the same galaxy preclude treating these settings as independent measurements.

## Passing settings out of 72

| Training | Statistic | 1% | 3% | 5% | 10% | 20% |
| --- | --- | ---: | ---: | ---: | ---: | ---: |
| Matched | Slope | 48 | 28 | 21 | 14 | 10 |
| Matched | Mean and slope | 47 | 24 | 16 | 8 | 6 |
| Matched | Seven speeds | 23 | 6 | 1 | 0 | 0 |
| Pooled | Slope | 44 | 0 | 0 | 0 | 0 |
| Pooled | Mean and slope | 44 | 0 | 0 | 0 | 0 |
| Pooled | Seven speeds | 11 | 0 | 0 | 0 | 0 |

At the tested ceilings from 3 percent upward no pooled rule passed any setting. The 1 percent slope result shows that the procedure can distinguish some members of this family. These discrete tests do not locate a physical threshold. The work fraction is an assumed upper bound and the halo fit targets synthetic QUMOND. The comparison does not determine the energy transferred to dark matter in DDO 154.

The pooled result combines uncertainty in stellar normalization and gas thickness. Separate them before assigning responsibility for the loss of recovery. A different classifier, a physically informed halo distribution or new measurements may change these rates. The published pilot pressure correction is held fixed. No independent galaxy is tested.

Verify with `sha256sum -c artifacts.sha256`.
