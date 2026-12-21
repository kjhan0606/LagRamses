# Signed radial accelerations in WALLABY J125956−192430 at four adopted centres

Grammar 1804743 repeated the grz stellar photometry and H I surface-density
fit about each of the four positions in the [aperture photometry](../dr2h_centre_1804734/).
At the optical centre the code reproduced the archived three-band mean
intensities, annular coverage, median stellar mass densities, nominal H I
profile and all signed accelerations to a relative tolerance of 1e-7.
The input native coadds, masks and integrated H I maps were checked against
their hashes on reading.

For each new centre we fix the disc orientation, optical ellipticity,
photometric sky, foreground reddening, H I source mask, angular comparison
radii and outer taper prescription. We repeat the two stellar mass fits and
fit a beam-convolved axisymmetric gas disc to the integrated brightness.
We solve the Newtonian and QUMOND Poisson equations for each mass model
over the same four combinations of grid, box, vertical thickness and taper
used in the [original calculation](../rar_p2_dr2h_predict_1773349/).
The gas cutoff uses the original common supported radius. Each refit checks
for a supported H I threshold crossing beyond the inner two test radii.

| Adopted centre | QUMOND at 0.5 beam | QUMOND at 1.5 beams |
| --- | ---: | ---: |
| Outer r-band light | −5.36 to −5.01 | −3.83 to −2.31 |
| H I catalogue | −1.51 to −0.98 | +2.09 to +2.98 |
| Group catalogue | −5.28 to −4.78 | −1.65 to −0.75 |
| SIMBAD | +3.58 to +4.44 | +6.84 to +8.29 |

Values are the extrema in units of 10⁻¹² m s⁻² across the two stellar
prescriptions and four numerical configurations. Positive points inward.
These ranges quantify model sensitivity and have no statistical confidence
level. At 2.5, 3.5 and 4.5 beams the force points inward in every case.
The four centres need not be equally likely. A circular orbit about a
chosen centre requires inward acceleration in the adopted axisymmetric
disc. This calculation does not establish the dynamical centre, the sign
of the force in the actual non-axisymmetric galaxy, or a model preference.
No resolved velocities were used. All five sampled radii for each model
are available in the four forces.csv tables.
