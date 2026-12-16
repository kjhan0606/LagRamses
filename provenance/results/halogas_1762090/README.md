# HALOGAS velocity-blind geometry screen

This research made use of data from WSRT HALOGAS-DR1. Verify each high-resolution image against the [release manifest](../halogas_inputs/README.md) and store its SHA-256. Exclude velocity maps and spectral cubes. Use no absolute H I calibration. In particular, BUNIT can refer to integrated radio intensity despite the column-density product name.

The [screen](../../tools/halogas.py) checks the celestial reference pixel and nearest S4G position within 120 arcsec against the existing 216 positions, both MHONGOOSE centre lists and all 87 LVHIS positions. Require no match within 120 arcsec and a unique S4G entry at that radius. Coordinates alone cannot certify independent status.

Use the positive four-connected component with largest total pixel weight. Estimate the projected axis ratio q from the square root of the ratio of the two intensity-weighted second moments about the S4G centre or, if absent, the reference position. Use the eigenvectors to define elliptical radii and enclose 95% of that component by weight. Demand a beam major axis divided by q of at most 32 arcsec. Also require a triple with 32 arcsec spacing and the first radius at least 32 arcsec on the 8 + 16k arcsec grid. Each ring must have support at all eleven opposing ray pairs about the major axis. These are morphology proxies. Finite thickness, beam convolution, companions, gas warps and masks can change q and support.

Grammar 1762090 at 58dfe0c8 verified all 24 maps and produced the [screen](screen.csv). Astropy reported celestial and date metadata adjustments. Three maps have Bmaj/q ≤ 32 arcsec, namely NGC 2403, NGC 5055 and NGC 5585. All three match prior positions. No new target meets all criteria. NGC 2541 has a unique S4G counterpart at 0.69 arcsec, conservative deprojected width 34.12 arcsec and 15 geometrically supported triples. The beam orientation deserves a separate sensitivity check. Do not reinterpret that check as a pass of the original screen.

Verify with `sha256sum -c artifacts.sha256`. The map hashes refer to data/halogas/dr1v2.
