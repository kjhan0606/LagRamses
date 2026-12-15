# DDO 133 gravity fields for nine deprojections

Grammar job 1754481 used [revision 1cd9dc0](https://github.com/kjhan0606/LagRamses/tree/1cd9dc0d8bff1a28410ff69e400565753980e132).
The [projection-only experiment](../ddo133_viewscore_1754439/README.md)
specifies the nine orientations. The offsets of 0 and ±2 degrees
in inclination and position angle test sensitivity around 38.9
and 20 degrees. They carry no probability weights.

The deprojection holds the observed sky centre, stellar flux weights,
mask restoration and extended component fixed. Stellar mass scales
with a mass-to-light ratio of 0.3. Each geometry transforms the
stellar sky coordinates and robust neutral hydrogen image to the
disc plane and deposits the mass on a 512 by 512 grid. Negative gas
pixels are redistributed within annuli with signed mass conserved.
The tracer profile uses signed annular sums from 44 to 231 arcsec.
The reference geometry must reproduce the original maps and density
profile. Both stellar and gas mass totals are checked at every view.

The pre-existing uniform-grid reference solver computes the Newtonian
baryon and QUMOND fields in a 32 kpc box with 62.5 pc cells. The
stellar and gas vertical exponential scales are 300 and 200 pc.
The [field arrays](products/fields.npz) contain the midplane cutouts
in that order for each view, plus the density profiles and offsets.
The [table](products/maps.csv) compares each cutout with the reference
geometry using the Frobenius norm of the change divided by the
reference norm. The zero-offset fields must agree with job 1753409
task 5 within 1e-22 m/s² absolute and 1e-10 relative tolerance.
These checks concern the prescribed uniform grid. No AMR accuracy
claim follows. The observed velocity field remains sealed.

The projected stellar mass is 3.661e7 solar masses and the gas
mass including helium is 1.399e8 solar masses in every geometry.
The reference midplane arrays reproduce the previous calculation
exactly at stored precision. Relative changes across the eight
other orientations range from 3.31% to 5.09% for Newtonian baryon
gravity and 2.29% to 3.68% for QUMOND. These values compare components
at the same disc grid coordinates. They include coordinate rotation
and do not directly measure changes in a sky velocity observable.
