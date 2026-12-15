# Beam requirements conditional on positive H I coverage

Grammar 1759383 at 0338a78d enumerated equally spaced triples among the [rings](../mhongoose_w1_1759360/products/rings.csv) with eleven opposing pairs at both published origins. The [code](../../tools/mhongoose_beamlimit.py) reproduces all four earlier zero counts at the respective spacings. For a spacing s and inclination i the conservative major beam ceiling is s cos(i). The [table](products/limits.csv) also tests an inner radius at least as large as s, as a check on proximity to the origin.

| Galaxy | Counts at 32 arcsec spacing | With inner cut | Largest beam admitting any triple with inner cut (arcsec) |
|---|---:|---:|---:|
| ESO 349-G031 | 2 | 0 | 11.89 |
| ESO 473-G024 | 4 | 2 | 22.63 |
| ESO 300-G016 | 1 | 0 | 11.51 |
| KKS2000-23 | 3 | 1 | 16.48 |

Prioritize ESO 473-G024 for independent source masks and primary-beam-corrected moment-zero maps from the [deep release](https://mhongoose.astron.nl/Public-Data-Release.html). The two candidate triples are (40,72,104) and (56,88,120) arcsec. KKS2000-23 also has (40,72,104) but requires combining W1 tiles for the sky check. These calculations hold the r15 footprint fixed while varying the hypothetical beam. Recheck the actual beam, source labels and emission in each higher resolution map before assigning usable radii. Positive emission alone cannot establish comparable baryonic accelerations or dynamical equilibrium. Keep velocities sealed.
