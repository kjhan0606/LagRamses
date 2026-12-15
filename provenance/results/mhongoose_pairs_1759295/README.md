# Matching the even baryonic force between four MHONGOOSE discs

This exploratory test follows the [centre review](../../rar_centre_review_20261215.md) and the [stellar registration experiment](../ngc1744_registration_1759254/README.md). The [original selection](../mhongoose_centres/README.md) concerned opposing sides within a galaxy. Those decisions stand. All four discs here have already entered method development. No measured velocity image, spectrum or rotation curve was opened. The published geometries can reflect kinematic information.

The [calculation](../../tools/mhongoose_pairs.py) uses the archived [three-disc samples](../mhongoose_odd_1752289/README.md) and [NGC 5068 forces](../mhongoose_nfield_1752801/README.md). Average the signed inward acceleration across eleven pairs of opposite rays about the projected major axis. This removes a spatially uniform frame acceleration at fixed positions. It also removes information about side differences. We check frame cancellation numerically for both fields in NGC 5068. Each ring requires paired gas support throughout and positive mean Newtonian and QUMOND accelerations. Individual emitters can lack circular support.

Each galaxy contributes nine possible triplets with 32 arcsec spacing. For distinct galaxies compare the three ordered log baryonic accelerations. Take the maximum absolute difference over all three radii and every independent combination of retained configurations. A match requires at most 0.05 dex. The middle-only diagnostic uses the same covered triplets. Each physical spacing depends on distance. The test imposes no match of angular resolution in kpc or gas fraction.

* Nominal uses the infrared centre, r00_t00, 125 pc mesh and stellar M/L 0.5. NGC 5068 uses the inner plane.
* Maps and mesh includes r10_t00 and 250 pc as well.
* Centres adds all archived origins and both NGC 5068 planes.
* Available M/L also admits 0.7 for the three discs with these force solutions. NGC 5068 has only 0.5.

The sector flag of one in the summary adds the NGC 5068 angular veto where applicable. Other discs use tracer coverage only. Additional survey exclusions and beam modelling would need a separate check. The [pair table](products/pairs.csv) gives the range of differences between galaxies in the logarithmic curvature of QUMOND divided by either the empirical RAR of the mean baryonic acceleration or the baryonic field plus the nominal spherical NFW halo. Curvature subtracts interpolation in log radius from the middle value. The [profiles](products/profiles.csv) store each configuration in dex with accelerations in SI units. These are intrinsic forces from periodic grids.

## Results

Grammar 1759295 at 753c3581 checked the twelve parent manifests and processed 648 triplet configurations. The [summary](products/summary.csv) below uses coverage before the additional NGC 5068 sector veto. Multiple comparisons share the same galaxies and rings.

| Configurations | Covered pairs | Middle only within tolerance | All three | Best maximum gap (dex) |
|---|---:|---:|---:|---:|
| Nominal | 251 | 6 | 0 | 0.17342 |
| Maps and mesh | 251 | 4 | 0 | 0.17695 |
| Centres | 207 | 0 | 0 | 0.21846 |
| Available M/L | 207 | 0 | 0 | 0.21846 |

All six nominal middle matches involve ESO 300-G014 and ESO 302-G014. For this pair the smallest maximum gap across three radii is 0.30301 dex. Coverage of ESO 302-G014 fails when both centres are required. NGC 5068 and NGC 7424 give the smallest nominal maximum gap across the full sample at middle radii 104 and 40 arcsec. This comparison also fails the NGC 5068 sector check.

The absence of matches constrains the use of these particular apertures. The data do not establish which gravity law gives a better prediction. Searching new radii in the same four galaxies would remain exploratory. Future selection should check coverage and the range of baryonic profiles across additional galaxies before investing in gas evolution.
