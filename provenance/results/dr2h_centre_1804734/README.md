# Does the detected central H I depression depend on the aperture centre?

Grammar 1804734 read the two checksum-verified WALLABY integrated-intensity images
and their associated two-dimensional channel counts. Each aperture uses the r-band
position angle and inclination from the archived optical fits. The major-axis
radii of the elliptical apertures are measured in units of the H I beam FWHM.
Compare the mean detected integrated brightness at 0–1 beam with the mean at
1–2 beams. The ratios use signed moment-zero values in Jy Hz per beam and
fractional pixel areas. Both annuli have selected emission across their
entire projected area for each centre in both fields. Selection of channels
along each line of sight can still omit flux. No deconvolution or pressure
correction enters the photometry.

| Aperture centre | J125956−192430 | J130235−113803 |
| --- | ---: | ---: |
| r-band fit | 0.447 | 1.128 |
| WALLABY H I catalogue | 0.787 | 1.388 |
| Kourkchi & Tully position | 0.404 | 1.089 |
| SIMBAD position | 1.354 | 1.104 |

[All apertures](annuli.csv) · [Ratios and pixel-integration check](contrasts.csv) · [Astrometry](../dr2h_alias_1804729/)

For the first field, replacing the optical centre with the SIMBAD position
reverses the brightness contrast. The inner aperture covers only 1.16 beam
areas. For the second field the centre is brighter in all four placements.
Ratios to the third annulus (2–3 beams) give the same qualitative ordering.
Changing the linear subpixel sampling from 4 to 8 changes either ratio by
at most 0.0081. This is numerical integration sensitivity, not measurement
uncertainty. The catalogue positions test sensitivity and need not be equally
credible dynamical centres. The calculation does not refit the stellar
photometry, estimate the force about a new centre, or measure a circular speed.
An interpretation of the inner two force predictions in J125956−192430
requires a joint mass-model and centre analysis.
