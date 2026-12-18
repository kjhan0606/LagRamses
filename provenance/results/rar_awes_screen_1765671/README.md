> **Exposure update, 2026-12-19:** A later search displayed NGC 5963 rotation-curve and NFW-fit information to this analyst. It is no longer a blind confirmatory target for this analyst. The earlier execution statements below remain historical. See the [exposure record](../../rar_p2_ngc5963_exposure_20261219.md).

# AWES candidates for an independent RAR comparison

Grammar job **1765671** completed the metadata screen at revision `691efb03`. The [summary](summary.json) gives 568 published models, 59 with at least seven reported rings, and eight with at least thirteen. Six survived the previous-sample and exact source-paper identifier exclusions and the AWES interaction and edge-on modelling flags. Four then had exactly one S4G match within 120 arcsec and a separation of at most 45 arcsec. [The full table](screen.csv) preserves the intermediate decisions.

The AWES parent sample was selected through kinematic modelling and inspection. Our screen did not read the reported rotation speeds. The 30 arcsec minimum modelling beam and nominal half-beam ring spacing motivate the thirteen-ring threshold as a preliminary sampling cut. Ring count and the areal beam count in the model mask do not establish six independent radial measurements or sufficient resolution for a particular feature. The listed positions are H I source identifiers, not fitted dynamical centres. [AWES methods and data release](https://doi.org/10.1051/0004-6361/202661305).

| AWES source | S4G match | Fitted rings | Offset (arcsec) | Disposition |
| --- | --- | ---: | ---: | --- |
| AHCJ111130.1+554022 | NGC 3556 | 23 | 8.7 | Excluded from this disc sample. Independent H I work lists an inclination of 81 degrees despite the AWES edge-on modelling flag of zero. |
| AHCJ120213.0+620759 | NGC 4041 | 14 | 16.1 | S4G mosaic and mask links verified. No released Apertif DR1 or DR2 spectral cube footprint contained the source position in the ASTRON query. Keep on hold while seeking a separately calibrated H I intensity map. |
| AHCJ123406.9+353058 | NGC 4534 | 14 | 19.4 | Excluded from the independent sample. The source lies about 11 arcsec from the AWES published kinematic example for NGC 4534, inside the 30 arcsec minimum beam. An exact identifier exclusion missed this nearby entry. |
| AHCJ153328.2+563336 | NGC 5963 | 13 | 3.2 | S4G mosaic and mask links verified. Apertif DR1 contains the source position in one observation with three beams and four sub-bands. Review the availability of a calibrated integrated H I map first. |

[Independent NGC 3556 inclination](https://doi.org/10.1088/1674-4527/ac7389). [AWES Appendix D identifies the NGC 4534 example](https://doi.org/10.1051/0004-6361/202661305). [NGC 4041 S4G products](https://irsa.ipac.caltech.edu/data/SPITZER/S4G/galaxies/NGC4041.html). [NGC 5963 S4G products](https://irsa.ipac.caltech.edu/data/SPITZER/S4G/galaxies/NGC5963.html).

## Apertif product coverage

The public [ASTRON TAP service](https://vo.astron.nl/) returned 0 and 0 products for NGC 4041 in DR1 and DR2. It returned 12 and 0 for NGC 5963. Each count used the exact source position in the full table above and the public cube footprint. The example reproduces the DR1 NGC 5963 product listing.

```sql
SELECT DISTINCT obsid, cube_key, cube_qual, beam_number
FROM apertif_dr1.spectral_cubes
WHERE 1=CONTAINS(POINT('ICRS',233.3675,56.559999999999995),coverage)
ORDER BY obsid, beam_number, cube_key
```

All 12 DR1 entries refer to observation `200329059` and beams 23, 29, and 36. Cube keys 0 and 1 are marked G for all three beams. Keys 2 and 3 are marked B for beams 23 and 29 and O for beam 36. Footprint counts and survey quality flags do not establish usable H I emission at the source position. The [Apertif DR1 service](https://vo.astron.nl/apertif_dr1/q/apertif_dr1_spectral_cubes/form) lists cubes by beam and provides separate dirty beams and primary-beam information. Any derived integrated map needs a documented cleaning mask, primary-beam correction or mosaic, noise estimate, and beam. The AWES release provides kinematic models and overview plots. We did not verify a standalone AWES integrated-intensity FITS product, download a spectral cube, or open rotation speeds.

NGC 5963 advances to an intensity-map feasibility check. The next sample decision needs the H I and stellar maps, a centre and inclination audit, a shared radial resolution and covariance model, and a force prediction registered before using the held-out rotation velocities.
