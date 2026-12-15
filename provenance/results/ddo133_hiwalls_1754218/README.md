# DDO 133 gas boundaries with an observed radial density profile

Grammar job 1754218 used [revision 471d37f](https://github.com/kjhan0606/LagRamses/tree/471d37feb5f3c70fbec99d5a51decc47badbf6d6).
Job 1754207 stopped on a duplicate profile table write. The corrected
run writes that table once and supplies all data here.
The [earlier test](../ddo133_faces_1754164/README.md) extrapolated
a log quadratic fit to the 88–187 arcsec annuli. The new test measures
the robust LITTLE THINGS H I intensity map in [18 annuli](products/density.csv)
centred at 44–231 arcsec with 11 arcsec spacing. The mass includes
helium. Surface densities divide the signed mass in each annulus by
its full deprojected area. This convention includes blanked pixels
as zero flux. The central ten annuli reproduce the previous densities
to a relative tolerance of 1e-10. No measured velocity enters.

For each radius the [profile](products/profiles.csv) averages the
natural logarithm of the annular surface densities with normalized
Gaussian weights in radius. The two widths are standard deviations
of 11 and 16.5 arcsec. The gas equilibrium uses the negative
logarithmic derivative of the same smoothed profile for pressure
support at 8 km/s. A centred difference in log radius checks the
analytic derivative. Each profile is normalized at 132 arcsec.
Smoothing and finite map support can bias the slope near the edges.

Both gravity models retain the original prescribed force maps.
Only the initial tracer equilibrium and its subsequent response
change. The gas grid has 1 arcsec spacing and 128 azimuths.
The relative face reconstruction from job 1754164 applies throughout.
The [audit](products/audit.csv) includes unforced equilibrium and
full forcing. Time steps follow the local stability prescription
for each domain. These comparisons include any time discretization
effects associated with changing the domain.

The [changes](products/changes.csv) compare the [complex third
harmonics](products/rings.csv) for QUMOND minus DC14 across six
radii. Width zero labels the old quadratic fit. The gap column gives
the vector norm in km/s. Wall gives the norm of the change from
moving both walls by an additional 12 arcsec. Inner repeats that
comparison after discarding both endpoint rings. Profile compares
with the old fit on the same domain. Smoothing compares with the
11 arcsec kernel. Each statistic uses the same viewing orientation
relative to the rotating forcing pattern.

## Results

At 120 Myr the first 12 arcsec extension changes the contrast by
0.687 and 0.725 km/s for the two smoothing widths, compared with
0.672 km/s under the earlier fit. The second extension changes it by
0.224 and 0.241 km/s, compared with 0.125 km/s previously. For this
case the measured profile leaves substantial domain dependence.
Changing the smoothing width on the widest domain changes the
contrast by 0.103 km/s. The H I map constrains the initial radial
profile but does not determine the flux across either edge.
