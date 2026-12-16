# HALOGAS beam orientation sensitivity

This research made use of data from WSRT HALOGAS-DR1. Grammar 1762110 at 3c09f144 uses the same [24 maps and geometry](../halogas_1762090/README.md). Represent the beam by the matrix of its two principal FWHM axes, rotate by the difference between beam and disc position angles measured east of north, then stretch the disc minor coordinate by 1/q. The largest singular value is the maximum projected width. Check the area factor, the upper bound Bmaj/q, the lower bound max(Bmaj,Bmin/q), circular beams and orthogonal cases.

The [table](beam.csv) uses arcsec for widths and degrees for the relative angle modulo 180. The min5 and max5 columns explore ±5 degrees in position angle and inclination on a one-degree grid around the H I moment geometry. These are stress tests with fixed nominal tracer support. They are not confidence intervals. The eligible flag indicates a possible candidate for independent geometry checks under the ellipse calculation only. The original conservative selection remains frozen.

Two objects meet the nominal ellipse criterion outside the coordinate matches and have a unique S4G neighbour. NGC 2541 has 15 supported triples, a 3.29 degree beam offset and a 27.44 arcsec width (24.00–32.45 in the trial grid). NGC 4414 has nine supported triples, a 23.36 degree offset and a 30.44 arcsec width (27.94–34.56). Both cross the 32 arcsec boundary. Check stellar geometry, kinematic exposure and the floating-image BLANK warning before using either object. Neither is an independent confirmation. No velocities were opened.

Verify with `sha256sum -c artifacts.sha256`.
