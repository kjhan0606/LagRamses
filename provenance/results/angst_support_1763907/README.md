# Opposing stellar and H I coverage in DDO 99 and DDO 190

Grammar 1763907 at f9594275 cross-checks the [S4G sky sectors](../angst_sky_1763883/README.md) against the [integrated VLA-ANGST maps](../angst_hi0_1763900/README.md). The [code](../../tools/angst_support.py) verifies eight map digests. It uses the same S4G centre, four isophotes, two intrinsic thicknesses and fixed angular boundaries east of north. Each [direction](pairs.csv) has 48 coverage values per weighting and mask convention, from three annuli at 40, 72 and 104 arcsec, two opposing sides and eight geometries. The reported fraction is the minimum. No observed velocities enter.

The [summary](summary.csv) starts from stellar pairs that meet the area cut and have both outer light medians above the sector sky scatter in every geometry. The finite column also requires both H I weightings to meet the same area cut on finite moment-zero pixels. The common column further requires positive finite intensity and column density at the same pixels within each weighting. These are area tests on matched angular regions. They do not require different instruments to have identical pixel grids. The [annular statistics](rings.csv) retain conditional medians of positive shared pixels. They do not account for the unobserved area, and cannot alone serve as total gas surface densities.

| Galaxy | Sectors | Area cut | Stellar only, phases 0 and ½ | Finite H I plus light | Common positive H I plus light |
|---|---:|---:|---:|---:|---:|
| DDO 99 | 12 | 50% | 2, 3 | 2, 3 | 2, 3 |
| DDO 99 | 12 | 75% | 0, 1 | 0, 1 | 0, 1 |
| DDO 99 | 24 | 50% | 5, 4 | 4, 3 | 4, 3 |
| DDO 99 | 24 | 75% | 1, 0 | 1, 0 | 1, 0 |
| DDO 190 | 12 | 50% | 4, 2 | 4, 2 | 4, 2 |
| DDO 190 | 12 | 75% | 3, 0 | 3, 0 | 3, 0 |
| DDO 190 | 24 | 50% | 5, 4 | 5, 4 | 5, 4 |
| DDO 190 | 24 | 75% | 3, 2 | 3, 2 | 1, 1 |

Both galaxies retain opposing directions at the 50 percent cut under both sector placements. At 75 percent the result depends on the boundaries. In DDO 190 the 24-sector masks also change the number retained. The phases are alternative descriptions of the same sky and nearby wedges share a beam. Keep both galaxies as candidates. This check does not demonstrate matched baryonic acceleration, a usable velocity signal or gravity discrimination. Keep velocities sealed until gas calibration, forces and predictive checks are complete.

Verify with `sha256sum -c artifacts.sha256`.
