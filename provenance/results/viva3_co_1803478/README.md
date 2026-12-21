# CO emission at the fixed Virgo H I apertures

The three galaxies passed the [H I spatial coverage test](../viva37_1803469/) and had no match within two arcminutes in the specified previous catalogues. Their H I beam widths exceeded 16 arcsec along the declared rays. We tested independent CO(2–1) maps at the same positions under the same 18 geometry trials per galaxy. The [VERTICO public native-resolution collection](https://www.canfar.net/storage/vault/link/VERTICO/public/products/co21_native) supplies the integrated intensity and integrated signal-to-noise ratio. The downloadable files are under https://www.canfar.net/storage/vault/file/AstroDataCitationDOI/CISTI.CANFAR/23.0018/data/ followed by the galaxy name, a slash, and the filename in [the input manifest](../vertico_viva37_inputs/co.sha256).

| Galaxy | Maximum deprojected beam on the tested rays (arcsec) | Common opposing pairs at 40, 72 and 104 arcsec for integrated S/N ≥ 3 |
| --- | ---: | --- |
| NGC 4383 | 10.39 | 0, 0, 0 |
| NGC 4651 | 9.73 | 1, 0, 0 |
| NGC 4654 | 10.49 | 11, 4, 0 |

Each count uses the intersection across both centres and all tested axis ratios and position angles, with reflection about the major axis. The upper limit is eleven at each radius. Even admitting every positive CO pixel, the outermost ring has zero common opposing pairs in all three galaxies. The result does not imply zero CO emission at every outer position or zero molecular mass. The higher resolution supplies adequate angular separation, but none of these three CO maps adds a galaxy to the fixed-aperture kinematic test. No observed speed entered either the selection or the coverage test. Job 1803478 saved all individual masks and the counts for thresholds of 0, 3 and 5.
