# NGC 5068 coverage and the S4G coordinate crossmatch

Grammar 1752769 completed on grammar015 in 13 s. The [registered
method](../ngc5068_inputs/README.md) uses no observed velocities.
All ten input checksums passed before and after the run.
The [position search](products/aliases.csv) over 2352 S4G entries
gives 11 single matches and five empty searches at 120 arcsec.
NGC 1371 matches NGC1367 at 0.066 arcsec and UGCA 307 matches
PGC043851 at 0.048 arcsec. Both have exclusions across one or
both sides of the adopted major axis. Neither adds a case with
unrestricted sectors. The earlier nine named matches remain valid.

The infrared centre of NGC 5068 lies 4.22 arcsec from the optical
position and 31.30 arcsec from the adopted ring centre. The aperture
has a corrected 3.6 micron flux of 406.65 mJy and stellar mass
3.87e9 solar masses at M/L 0.5. The neutral gas masses including
helium are 1.27e9 and 1.40e9 solar masses. The largest absolute
disc coordinate is 28.81 kpc, within the 64 kpc source grid.
See the [geometry](products/geometry.json) and [coverage](products/coverage.csv).

All nine triplets pass the positive tracer test for all twelve
combinations. Under the additional sector mask, every inner-plane
triplet intersects the excluded region for each angular convention.
For the outer plane, all nine triplets remain clear in both conventions
at the ring centre. At the photometric and optical positions, all
nine intersect the sector for increasing sky angle, and none for
decreasing sky angle. No triplet survives every centre and orientation.
The sector test is our additional selection on the published radial
profile mask. The mask gives no measurement of a velocity error.

The 12 source arrays remain in /gpfs/kjhan/RAR_QUMOND/analysis/mhongoose_n5068_1752769/products.
The original manifest covers 94 MB of compressed arrays in addition
to the archived small tables. The gravity test retains the full mass
and reports the original optimistic selection separately.

## Additional diagnostics fixed before force calculation

Use all 64 azimuths on each ring for a complementary shape test.
Require positive inward accelerations at all 64 azimuths and all
three radii for each model. Measure the middle log median inward
acceleration minus the interpolation between the two endpoint log
medians in log radius. The QUMOND minus halo difference in dex
equals twice the corresponding difference for the logarithmic
circular speed inferred from the median force. Report range and
sign agreement at the same triplet under both reductions, both
reference frames, grid spacing, centre choice, and orientation.
The selection on matched accelerations remains unchanged. Conditional
shape differences provide no comparison with measured rotation.
