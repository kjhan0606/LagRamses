# Imaging checks for VLA-ANGST candidates

Grammar job 1763831 uses the [five frozen metadata candidates](../vla_angst_metadata/README.md).
It reads the ten registered S4G photometry and mask images and the
non-velocity columns from [IRSA TAP](https://irsa.ipac.caltech.edu/TAP/).
The [pipeline description](https://irsa.ipac.caltech.edu/data/SPITZER/S4G/docs/pipelines_readme.html)
identifies masked pixels by nonzero values. The analysis preserves signed
light and adopts the catalogue centre. For each of the four outer
isophotes we use intrinsic disc thicknesses of 0 and 0.2 to estimate
inclination. We project each published VLA-ANGST beam ellipse into the
disc plane and take its largest FWHM. The 32 arcsec beam threshold and
the apertures at 40, 72 and 104 arcsec reuse the earlier screen.

The photometry gives the mean and median in 8 arcsec rings. We subtract
the median of sector medians in a sky annulus with radii 145 to 185
arcsec. The sky scatter is the scaled median absolute deviation of
the 12 sector medians. It is a measure of sensitivity to the sky
choice, not an uncertainty on an individual galaxy measurement.
All images have SIP coefficients without the SIP suffix in the header.
We compare the published distortion and the linear approximation.
The greatest median shift over the tabulated rings is about 0.00032
MJy per sr. The SIP prediction can differ strongly at the image corners.
The tabulated light remains a foreground and imaging sensitivity test.

| Galaxy | Largest natural beam in disc plane, arcsec | Largest robust beam in disc plane, arcsec | Minimum outer valid pixel fraction |
| --- | ---: | ---: | ---: |
| DDO 6 | 45.2 | 27.3 | 0.59 |
| DDO 99 | 22.0 | 12.3 | 0.79 |
| DDO 181 | 21.0 | 12.0 | 0.92 |
| DDO 183 | 58.7 | 33.7 | 0.89 |
| DDO 190 | 17.6 | 12.3 | 0.91 |

DDO 99 and DDO 190 have a projected beam below 32 arcsec in all eight
geometries for both weightings. In the same runs the smallest median
at 104 arcsec is about three times the largest sky scatter. DDO 181
passes the beam condition but its outer light is comparable to the sky
scatter. DDO 6 and DDO 183 change beam status with weighting or geometry.
Prioritize the integrated gas maps of DDO 99 and DDO 190. A beam and a
stellar image cannot establish opposing H I coverage. No rotation
curve, velocity map or spectral intensity was read.
