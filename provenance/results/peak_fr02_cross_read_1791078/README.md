# NGC 2403 with incomplete refinement across observed radii

The previous [FR02 comparison](../peak_fr02_amr_1789450/) kept each
measurement ring inside the finest mesh. This test places the two
finest x boundaries at −2 and +2 kpc. The inner ring at 1.77 kpc lies
inside both boundaries. The rings at 2.18 and 2.57 kpc cross them.
The maximum y extent and vertical refinement stay unchanged at each
level. Cells immediately outside the x boundaries have twice the fine
cell width. We reuse the stellar and H I profiles, the integrated column
masses, the 64 kpc periodic box, and the prescribed NFW halo. The
diagnostic uses GMRES(200) and the native composite gradients. No
cosmological expansion, external field, live halo or feedback enters
this static calculation.

Grammar [1791064](../peak_fr02_cross_1791064/) and
[1791065](../peak_fr02_cross_1791065/) used stellar mass-to-light
ratios 0.5 and 0.7. Both Poisson solves met the 1e−9 tolerance at
125 and 62.5 pc. The gas and stellar masses agree with the integrated
inputs to within 1e−10 in relative terms. The scripts write no RAMSES
snapshots or backups.

The reader pairs cells above and below the disc. It interpolates
each column in y at its actual spacing and then interpolates between
column centres in x. It reproduces all 64- and 1024-angle reference
medians in the original geometry. The local contrast is the central
log acceleration minus the line between the other two points in log
radius and log acceleration. C denotes the QUMOND contrast minus
the baryons plus NFW contrast. The shift is C for the restricted mesh
minus C for the original mesh at the same spacing.

The three median estimators use the radial acceleration before the
logarithm. Annulus, diameter and sectors45 average acceleration. Each
sector spans 45 degrees, paired with its opposite. The shift fraction
uses the absolute 64-angle reference median of C as its denominator.
The [circular projection](../peak_fr02_projection_1791108/) instead
fits speeds. In both cases the shift includes all effects of changing
the hierarchy, including source averaging, vertical sampling,
interpolation and the nonlocal field solution.
