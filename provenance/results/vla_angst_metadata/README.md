# VLA-ANGST imaging metadata before access to velocities

The [survey paper](https://doi.org/10.1088/0004-6256/144/4/123) gives
coordinates, adopted distances and optical sizes in Table 1 and the
natural and robust beam axes in Table 3. The preprint is
[arXiv:1208.3737](https://arxiv.org/abs/1208.3737). The [screen](screen.csv)
joins all 35 objects, including six non-detections and the possible M81
spiral arm feature. No observed velocities, spectral maps or H I
pixels were used. Compare nearest positions within 120 arcsec in the
project's SPARC, LITTLE THINGS, LVHIS, MHONGOOSE and HALOGAS lists.
Require a unique S4G coordinate match within the same radius to flag a
metadata candidate. The latter flag indicates data availability and
coordinate separation. It cannot certify absence of earlier kinematic
work or validate the radial coverage.

Five objects pass the metadata screen. DDO 6, DDO 99, DDO 181, DDO 183
and DDO 190 have robust beam major axes of 7.2, 7.7, 7.6, 7.6 and
10.8 arcsec. For the earlier conservative 32 arcsec deprojection limit,
divide each major axis by 32 arcsec to obtain the required projected
axis ratio. The actual ratios and support at the three radii would
require the calibrated integrated maps. DDO 99 has the largest listed
optical diameter of the five, 3.1 kpc. Optical diameter is not a
measurement of usable H I radial support.

The [NRAO data product page](https://science.nrao.edu/science/surveys/vla-angst/data-products)
describes two integrated intensity reductions. The page returned
HTTP 404 from the working host, so no VLA-ANGST image has been admitted.
The candidates remain provisional while the integrated maps are located.
The existing excluded HALOGAS targets remain excluded.

For reproduction, extract preprint pages 29 to 30 and 41 to 43 with
`pdftotext -layout`. Pass the two text files, the registered S4G
catalogue, and a fresh CSV path to `provenance/tools/vla_angst_metadata.py`
from the repository root. The other lists come from the recorded
project archives. The run does not read velocity columns.

The five 3.6 micron images and their corresponding masks are staged
under `data/vla_angst/s4g/`. The
[photometry manifest](s4g_inputs.csv) pins the IRSA URLs, SHA-256
digests, dimensions, and image units. All image and mask shapes agree.
No stellar mass is inferred from the registration alone.
