# IRAC centre sensitivity in DDO 168

Grammar 1755630 at 1082f1f used [IRAC channel 1](https://things.cv.nrao.edu/littlethings/ddo168/spitzer/UGC08320_irac1.fits) and the two [catalogue coordinates](../rar_feature_sample_20261203/centres.csv). The failed coverage assumptions in 1755600 and 1755612 motivated measuring the footprint and moving sky sectors inward. The symmetry check in 1755621 required aligning the outer radius to the 3 arcsec lattice. The final image has full finite coverage through 150 arcsec from the catalogue midpoint. All centre measurements and filter supports fit there. Sky sectors use finite pixels only.

We use 7 or 15 pixel median filters followed by Gaussian smoothing with 3 arcsec dispersion, a constant or planar sky from sector medians at 145 to 180 arcsec, or a constant sky from 130 to 145 arcsec. Outer starlight may influence these backgrounds. Signed first moments use fixed circular apertures of 60, 90 and 99 arcsec at the catalogue midpoint. This choice can draw moments toward that point. A second method minimizes mean absolute differences between opposite image samples around a moving trial centre from both catalogue starts. Subtracting a constant cancels in that difference. The largest separation of the two optimized starts was 2.76 arcsec.

The 36 values give a descriptive coordinate median of (198.6123334, +45.9244590) deg ICRS, 20.08 arcsec from SPARC and 18.12 arcsec from LITTLE THINGS. The largest offset from this median is 5.82 arcsec. This is sensitivity to analysis choices. External astrometric registration, stellar population variations and the dynamical centre remain unverified. No velocity or gas data enter.

[Measurements](products/centres.csv) · [Summary](products/summary.csv) · [Coverage](products/coverage.csv)
