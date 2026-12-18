# SkyMapper DR4 image metadata for three blind candidate positions

Grammar job 1778897 completed in 22 seconds with exit code 0. It queried
the [SkyMapper DR4 image service](https://skymapper.anu.edu.au/how-to-access/)
at the same three coordinates used in the prior
[optical coverage checks](../rar_p2_sia_alt_1778682_1778683/). Each request
required one image to cover a square of side 134.14 arcsec. Only image
metadata were requested. No target image pixels, spectral cubes or
observed rotation velocities were accessed. A documented positive-control
position returned 32 rows across all four bands.

| Fixed position | g | r | i | z | Main-survey r |
| --- | ---: | ---: | ---: | ---: | ---: |
| WALLABY J130311-172230 | 12 | 8 | 12 | 14 | 2 × 100 s |
| WALLABY J130323-172339 | 9 | 8 | 10 | 9 | 3 × 100 s |
| WALLABY J131331-160600 | 7 | 5 | 11 | 11 | 0; five 5 s short exposures |

The entries count image metadata rows, not independent galaxies or
successful surface-brightness measurements. The first two positions
have 100 s main-survey exposures in all four filters. The third has
main-survey g, i and z exposures, but only five short r exposures in
the returned rows. Exposure depth, masked coverage, sky errors, PSF,
foreground contamination, and the effect of partial H I overlap remain
to be measured. No candidate has passed the optical or kinematic
eligibility criteria from this metadata query alone.

The [DR4 description](https://doi.org/10.1017/pasa.2024.53) states that
the service supplies individual CCD images and masks, with sky not
subtracted and without the catalogued spatial zeropoint gradient applied.
The SkyMapper filter curves differ from DECam curves. Consequently the
existing DECam grz inverse-variance and stellar-population pipeline
cannot be applied unchanged. Any later stellar profile needs image and
mask inspection, background estimation, a suitable calibration and
SkyMapper passbands. Kinematics remain masked until the relevant sample,
prediction and decision rule are frozen.

`metadata_*.csv` are the returned service tables. `inventory.json`
records the requested positions, parameters, status and band counts.
The original job verified its inputs and artifacts. The compact archive
contains the complete metadata responses and no image data.
