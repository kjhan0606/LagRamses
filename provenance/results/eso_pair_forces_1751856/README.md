# Same-source QUMOND and halo comparison

Grammar 1751856 completed on grammar054 in 41 s. Peak step memory was
1973268 KiB. The [input audit](../eso_pair_sources_1751832/README.md)
specifies the aperture, tracer masks, geometry, and heights.
The source plane uses cloud-in-cell assignment at 125 pc and exact
cell averages of the vertical exponential. The periodic field reference
uses a 250 pc mesh and two Poisson solves for QUMOND. The calculation
provides no test of AMR boundaries, cosmological galaxy formation, or
stellar dynamics. No observed velocities entered the calculation.

[Counts](products/counts.csv) require every sample to point inward
both before and after origin subtraction. At the adopted dynamical
origins no triplet satisfies both positivity tests for either galaxy.
At the infrared origin eight triplets retain both coverage and inward
forces in ESO 300-G014. Only one survives in ESO 302-G014. The smallest
maximum opposing discrepancies at fixed stellar M/L of 0.5 are 0.20649
and 1.26522 dex. Neither passes 0.05 dex.

The [speed table](products/curves.csv) reports the square root of radius
times the median inward acceleration over 64 azimuths. In ESO 300-G014
at 136 arcsec, the raw prediction around the infrared origin gives
81.54 and 80.50 km/s for QUMOND against 71.66 and 71.46 km/s for
baryons plus the prescribed NFW halo. The two numbers per model refer
to r00_t00 and r10_t00. The differences describe intrinsic forces
without pressure support or beam projection. The nominal halo follows
the project's stellar mass assignment, with no fit to velocities.

The [opposing contrasts](products/contrasts.csv) use accelerations.
A spherical halo cancels exactly for each opposing pair. The calculation
checks the cancellation and the decomposition into a local empirical
response and a QUMOND residual wherever both sides have inward forces.
A follow-up test allows every positive constant stellar mass-to-light
ratio at fixed resolved light, gas mass, geometry, and disc thickness.
