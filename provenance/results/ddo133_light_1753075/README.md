# Light and centres in DDO 133

Grammar 1753075 finished on grammar007 in 4 s at revision
[0e87554](https://github.com/kjhan0606/LagRamses/tree/0e8755481ae1e31fd5cb8f49382bb694d238b075).
The [fixed aperture procedure](../ddo133_light_inputs/README.md)
uses the public 3.6 micron mosaic, mask, catalogue, and P3 table.

The [P3 position](products/geometry.json) matches the catalogue to
0.000006 arcsec within rounding. The centre adopted by Iorio et al.
lies 12.99 arcsec east and 13.71 arcsec south of the P3 position.
The separation reaches 18.88 arcsec or 320 pc at 3.5 Mpc.
The two positions imply different sampling rings.

At 170.5 arcsec the [restored mosaic](products/photometry.csv) gives
13.30 mJy before aperture correction. The uncorrected P3 profile gives
10.54 mJy and the corrected P3 profile gives 9.61 mJy. A positive sky
shift of 0.001657 MJy per steradian removes 1.94 mJy from the restored
aperture. A single shift of the quoted size cannot account for the full
difference at 170.5 arcsec.

The [outer region](products/outer.csv) from 170.5 to 414 arcsec gives
9.76 mJy in the restored mosaic. The same increase in the sky leaves
0.27 mJy. The P3 curve gives 5.01 mJy before correction and 4.54 mJy
after correction. The sky response uses the difference of aperture
areas. The comparison cannot determine an outer disc mass uniquely.
The sky interval represents a sensitivity test, without a statistical
significance or a bound on other photometric systematics.

## Design for the paired gravity experiment

Retain all 15 corrected P3 annular luminosities in both models. Use
the masked mosaic to place light inside each annulus. Map positive
pixels to a nonnegative surface density by rescaling the total to the
corrected P3 annular luminosity. Restore masked pixels before rescaling.
For a sensitivity case add the P3 increments from 170.5 to 220, 220
to 300, and 300 to 414 arcsec at uniform surface brightness within
each elliptical annulus. The experiment tests two choices for the
faint outskirts. No catalogue sky shift enters the gravity source.
Hold the stellar mass to light ratio at 0.5. Use the natural and robust
H I maps separately, multiply by 1.33 for helium, and omit molecular gas.

Keep the sky registration. Use both centres separately and the two
fixed position angles of 0 and 20 degrees at 38.9 degrees inclination.
Treat the same numerical radii about the P3 centre as a geometric
sensitivity test. Published ring velocities cannot be transferred
to a different centre. Carry all nonzero H I pixels. Redistribute
negative contributions within annuli as in the earlier ESO calculations.
Test the positive H I coverage of 11 pairs of opposite rays on each
ring without using observed velocities. The centre of the mass
distribution need not coincide with either assumed reference point.
