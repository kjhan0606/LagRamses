# Independent VLA coverage of the NGC 4808 apertures

Grammar job 1765172 at revision 7e541fc4 completed with checksum-verified
inputs and outputs. The analysis reads only integrated-intensity and
integrated-intensity S/N FITS planes. The frozen high-resolution WALLABY
geometry supplies the two centres, three axis ratios, three position
angles, and fixed 40, 72, and 104 arcsec deprojected radii.

The [CANFAR VERTICO companion release](https://www.canfar.net/storage/vault/list/VERTICO/public/multiwavelength/viva/products/v1.2.3/NGC4808)
provides an independently observed VLA H I reduction. FITS HISTORY records
AK228 and AC796, Briggs robustness -1 reimaging, and subsequent convolution
and reprojection. Use the delivered header beam (16.997 by 16.507 arcsec,
PA -49.38 degrees), not the 15 arcsec filename token or the 40.01 by 35.53
arcsec image in [Table 2 of the VIVA atlas](https://www.astro.yale.edu/viva/papers/viva_atlas.pdf#page=6).
The intensity map header reports K km/s despite the filename's Jy/beam
token. No amplitude comparison is made here.

At the three fixed radii the VLA map contains respectively 11, 3–11,
and 0–3 opposing pairs over the 18 geometries. The largest positive
connected component and additional S/N cuts of 3 and 5 give identical
pair counts. No VLA pair fills a gap in the high-resolution ASKAP map.
The trial ray widths range from 16.98 to 22.06 arcsec after deprojection,
above half the 32 arcsec ring spacing. NGC 4808 therefore remains outside
the registered independent kinematic test. The selected intensities
describe the released mask and do not determine the H I extent at
arbitrary sensitivity.
