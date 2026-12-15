# What caused the false QUMOND decisions?

Grammar 1757191 at e7f97b87 used the [paired synthetic spectra](../ddo133_quadnoise_1754679/README.md). Replaying the [C1 decomposition](../ddo133_c1parts_1757018/README.md) recovered all 32 original source, age and score count vectors for the four retained scores. The local bend distances and acceptance decisions also matched all 4,608 placements.

At 85 Myr, using full C1, add the four-zone template to the spherical and one-zone candidates. Keep the same covariance, two acceptance radii, noise placements, centre choices and twelve candidate ages. Each row contains 576 correlated placements.

| Input | Halo candidates | Q only | Halo only | Both | Neither |
|---|---|---:|---:|---:|---:|
| Four zones | Sphere and one | 358 | 6 | 175 | 37 |
| Four zones | All | 9 | 26 | 524 | 17 |
| QUMOND | Sphere and one | 550 | 0 | 2 | 24 |
| QUMOND | All | 318 | 3 | 234 | 21 |
| One zone | Sphere and four | 101 | 12 | 407 | 56 |
| One zone | All | 6 | 55 | 502 | 13 |

With fixed thresholds adding a candidate can only decrease the minimum halo distance. Every lost Q-only decision must move to both. The code verifies this for each placement. The 20 extra correct four-zone detections all came from the previously rejected set. For QUMOND inputs the same change removes 232 unique correct decisions. Swapping the one-zone template for the four-zone template exposes the reverse omission risk.

No expanded-library cell reaches both proposed targets of 461 unique correct and at most 28 unique wrong, across the four scores and eight source-age pairs. The thresholds were calibrated on spherical and one-zone halos plus QUMOND at 60 Myr. The expanded library includes the injected halo family and serves as a sensitivity test. These frequencies have no cosmological weighting. DDO 133 observed velocities remain withheld.

[All counts and transitions](products/summary.csv) · [Noise folds](products/folds.csv)
