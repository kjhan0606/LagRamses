# Four-radius imaging candidates in MHONGOOSE DR3

Grammar 1775143 reproduced both original r05 tables byte for byte
before applying the [spacing rule](../mhongoose_dr3_screen_inputs/scaled.md).
All eleven targets and all three profile lengths are in summary.csv.
IC 1954, NGC 1672 and ESO 362-G011 pass the four-radius H I screen.
Only NGC 1672 passes five radii. Its bar and incomplete outer CO coverage
still apply. The finer IC 1954 map failed at 136 arcsec. A detection
at lower angular resolution cannot override that limitation.

ESO 362-G011 (J0516-37) is the additional candidate. At radii 40,
96, 152 and 208 arcsec seven common opposing pairs include the major
axis. The 56 arcsec gap spans 4.235 kpc. The H I map gives projected
axis ratio 0.326. S4G reports ellipticity 0.744, so repeat the test
at the stellar axis ratio 0.256 before drawing any kinematic inference.
Use the same four radii for all three candidates. Require every original
directional test as well as both centres under the stellar orientations.
The S4G reference isophote of ESO 362-G011 is at 150 arcsec.

The [IRSA source page](https://irsa.ipac.caltech.edu/data/SPITZER/S4G/galaxies/ESO362-011.html)
links the P1 mosaic, P2 mask and P3 ellipse profile listed in eso362.sha256.
The separate folder data/mhongoose/dr3_eso362 holds those files and the
IRSA TAP s4gcat row for object ESO362-011 (photometry.csv, copied as
eso362.csv). The image screen did not inspect velocity data.
