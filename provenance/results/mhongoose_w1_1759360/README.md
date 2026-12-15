# First coverage check of four additional MHONGOOSE dwarfs

Grammar 1759360 at 6795d32d used the [archived inputs](../mhongoose_w1_inputs/README.md) and [coverage code](../../tools/mhongoose_w1.py). Neither published origin of any candidate lies within two arcminutes of a SPARC entry or any of the 2352 returned S4G catalogue positions. Published centre choices still incorporate prior kinematic information. No measured velocity data were opened.

| Galaxy | Beam major axis (arcsec) | Conservative spacing (arcsec) | Common rings | Triples |
|---|---:|---:|---:|---:|
| ESO 349-G031 | 35.86 | 64 | 6 | 0 |
| ESO 473-G024 | 35.13 | 64 | 8 | 0 |
| ESO 300-G016 | 35.97 | 64 | 5 | 0 |
| KKS2000-23 | 33.82 | 80 | 7 | 0 |

The [rings](products/rings.csv) use positive nearest pixels on the low-resolution r15_t00 integrated intensity map. This preliminary check omits source segmentation and may include unrelated emission. Higher resolution may change coverage in either direction.

The [W1 table](products/light.csv) compares the median inside a 32 arcsec deprojected radius with the median of twelve sector medians between circular sky radii 270 and 320 arcsec. Divide the excess by 1.4826 times the median absolute deviation of the sector medians. The survey and ring origins give 15.41 and 6.33 for ESO 349-G031, 7.57 and 3.73 for ESO 473-G024, and 6.53 and 1.28 for ESO 300-G016. These are unmasked background contrasts in image units normalized by sky variation. Foreground objects, diffuse light and correlated noise limit interpretation. Neither tile of KKS2000-23 covers all sky sectors individually. No stellar mass calibration or gravity inference follows from this test.
