# ESO MUSE coverage of the frozen Virgo apertures

Job 1803551 checked the union of the ESO archive footprint polygons for public reduced MUSE cubes covering 656–664 nm. The archived ADQL queries and product metadata are in [virgo_muse_inputs](../virgo_muse_inputs/). No spectra, velocity maps, or cube intensities entered the test. Multiple products may overlap or repeat a pointing. Polygon coverage gives an optimistic upper bound on usable spectra.

We used the same eleven opposing azimuth pairs at 40, 72, and 104 arcsec as the H I and CO tests. Each pair must survive the two centre choices and all nine combinations of projected axis ratio and position angle. We then require reflection symmetry about the projected major axis. The fixed selection requires at least seven common pairs including the major axis.

| Galaxy | Products | Pairs at 40″ | At 72″ | At 104″ | Common major axis |
| --- | ---: | ---: | ---: | ---: | --- |
| NGC 4383 | 16 | 11 | 0 | 0 | No |
| NGC 4651 | 3 | 11 | 0 | 0 | No |
| NGC 4654 | 8 | 11 | 11 | 10 | No |

NGC 4654 covers all eleven pairs for the catalogue centre and at the nominal position angle for the S4G centre. At the S4G centre, rotating the major axis by −5 degrees removes bilateral coverage on the 104 arcsec major axis for each of the three axis ratios. The other ten pairs survive. The existing MUSE products alone do not satisfy the original selection. The missing measurement is spatially specific. A different spectroscopic exposure at the outer major-axis position could change the decision. The result does not constrain the gas velocity or the force law.

The [VESTIGE public release](https://mission.lam.fr/vestige/data.html) lists VCC801, N4651, and VCC1987 at the three galaxy positions. Only VCC1987 (NGC 4654) is flagged as including science FITS cutouts. The narrowband images measure line emission. They supply no Doppler velocity at the missing position. No quantitative line detection was inferred from the release table.
