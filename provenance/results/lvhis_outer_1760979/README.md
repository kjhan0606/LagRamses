# Survey-centred H I coverage on four wider LVHIS grids

Grammar 1760979 used 9d896fed and the [registered images and angles](../lvhis_outer_inputs/README.md). All 69 geometrically possible triples have finite positive integrated emission at all 11 opposing pairs on all three rings about the survey position. The [middle radii](screen.csv) comprise 55 triples in Circinus, eight in ESO 215-G?009, five in NGC 3621 and one in IC 4662. The [masks](rings.csv) also include radii outside the selected triples. The offset is to the map reference pixel, which need not mark the stellar centre.

Astropy issued [metadata warnings](fits.log), including an invalid integer BLANK convention on floating data. The celestial sample round trip passed to 0.001 arcsec. The positivity check does not certify signal to noise, foreground rejection, or a physical emission mask. Confirm blank handling before interpreting fluxes. Only integrated maps entered. No measured rotation or spectral information entered the score.

These are overlapping apertures in four exploratory galaxies. None passes the original 32 arcsec beam requirement. Obtain an independent light centre and check previous kinematic exposure before any prospective classification. The projected angular spacing in ESO 215-G?009 is the smallest of these four, but its low inclination warrants explicit projection tests.

Decompress summary.txt.gz before verifying artifacts.sha256.
