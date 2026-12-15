# Spatial resolution of the DDO 168 and NGC 300 development pair

Grammar 1755570 used d94398c and the [input manifest](../sparc_pair_inputs/urls.txt). It supersedes 1755567, whose automatic inclusion of untagged distortion terms caused inverse WCS warnings. For the S4G footprint only, we use the declared TAN projection without those coefficients. The round trip meets 0.001 arcsec internally. Absolute registration still requires field stars. The beam results agree between runs. The P3 table is inventoried for later photometry. No rotation speeds or cubes entered this run.

We retained the [three fixed radii](../sparc_gas_precision_1755541/README.md) of each galaxy. For each inclination, we sampled 180 position angles east of north at one-degree intervals, with 360 nearest-pixel samples per ring. Coverage gives extrema across position angles. A finite or positive pixel alone establishes neither signal quality nor mask validity. The outer NGC 300 stellar ring has 93.1 to 100 percent finite samples at 42 degrees before masking.

The geometry screen requires the larger deprojected Gaussian FWHM to fit within both gaps. We rotate the beam axes into disc coordinates and stretch the minor coordinate by secant inclination. The largest singular value gives the width. Counts measure orientation sensitivity and carry no probability interpretation. Even passing rings may have correlated errors.

* [DDO 168 LITTLE THINGS](https://things.cv.nrao.edu/littlethings/ddo168/HI/) passes at all sampled orientations and inclinations. At 63 degrees the two worst widths are 27.65 and 17.28 arcsec for a 39.80 arcsec gap. Signed whole-image integrals are 59.86 and 63.92 Jy km/s after dividing by Gaussian beam area in pixels and converting m/s to km/s. Their difference motivates a common-aperture check. It cannot directly determine local gas acceleration uncertainty.
* [NGC 300 ATCA](https://astro.tobias-westmeier.de/tools_data_ngc300.php) from [Westmeier, Braun and Koribalski (2011)](https://academic.oup.com/mnras/article/410/4/2217/1004372) passes at 11, 7 and 5 orientations for inclinations 32, 42 and 52 degrees. At 42 degrees the width spans 180.08 to 242.31 arcsec for a 180.48 arcsec gap. Keep this pair for development. Require finer imaging or an explicit beam-convolved recovery test before interpreting local bends.

These beams describe the downloaded maps only. The original SPARC rotation-curve resolution remains a separate question. HI masses assume optically thin gas at the adopted distances and exclude helium. No gravitational model was ranked.

[Beam and flux table](products/summary.csv) · [Ring coverage](products/coverage.csv)
