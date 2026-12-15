# MHONGOOSE positions on the released image grids

Grammar 1752132 took 5 s on grammar037. The step used 107644 KiB peak
memory. The [data register](../mhongoose_centres/README.md) gives the
geometry, published selection, and infrared query. All 16 r15_t00
image headers give a 7 arcsec pixel. The [position comparison](products/positions.csv)
uses spherical offsets and the full FITS world to pixel transformation.
The [reference positions](products/r15_astrometry.csv) give offsets in
pixels from CRPIX, with increasing image x toward the west.

All 16 Table 1 positions agree with CRVAL within 0.000002 arcsec.
The Table 2 offsets from Table 1 differ from integer pixel steps by
at most 0.01201 pixel per coordinate. The signed displacement points
south in 16 cases and southeast in 14 cases. Every position differs
by at least two pixels in the north coordinate to the precision of
the tables. Rounding to the nearest pixel would shift a coordinate
by at most half a pixel. A zero versus one based pixel convention
changes a coordinate by one pixel. Neither operation alone explains
the observed displacements, allowing 0.15 arcsec for coordinate
precision. No correction or probability distribution follows from
the offsets. The calculation cannot identify the origin of the pattern.

Of nine named S4G matches, eight lie closer to Table 1 than Table 2.
NGC 1744 is the exception. The named query can miss catalogue aliases.
At two arcminutes, three of 16 survey positions match SPARC. NGC 1744
and NGC 7424 have named S4G photometry, no published excluded sectors,
and no SPARC match. NGC 1744 has already served in development.
[NGC 7424](../mhongoose_ngc7424_1752108/README.md) provides another
source test. The near face-on geometry makes kinematic interpretation
sensitive to inclination. The comparison used no measured velocities.
