# Local and ring-scale angular momentum checks

Grammar 1754565 used f89b23f to repeat the [initial state audit](../ddo133_morphinit_1754557/) with 11 and 16.5 arcsec Gaussian smoothing of log gas density. Each profile has the same radial gravity as the corresponding cold control. The 11 arcsec test must reproduce the archived minima and counts. No velocity map is used.

| Width (arcsec) | States with a negative gradient anywhere | Negative within 110–165 arcsec | Negative without pressure within 110–165 arcsec | Smallest adjacent ring increase (kpc km/s) |
|---|---:|---:|---:|---:|
| 11 | 76/190 | 2/190 | 0/190 | 0.369 |
| 16.5 | 8/190 | 2/190 | 0/190 | 0.557 |

At both widths only the Iorio-centred DC14 cases with dc = −0.11 and ds = 0 or +0.15 have a negative derivative of squared specific angular momentum inside the comparison interval. Within that interval the [affected cells](products/locations.csv) are confined to 163–165 arcsec on the 1 arcsec grid. In the 11 arcsec profile the ds = 0 case is nearly marginal at 165 arcsec. Dropping the gas pressure term removes these local reversals. The six ring centres 110, 121, 132, 143, 154 and 165 arcsec show increasing specific angular momentum in every case. The minimum cold increase is 7.546 kpc km/s.

The difference between the local derivative and ring differences cautions against inferring a resolved reversal. The grid test cannot establish stability through 240 Myr. Retain the flagged cases in the main grid and test the leverage of the outermost ring when interpreting their morphology.

[All 380 checks](products/checks.csv)
