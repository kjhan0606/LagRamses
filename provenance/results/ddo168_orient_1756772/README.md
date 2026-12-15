# DDO 168 orientation and streaming sensitivity

Grammar 1756772 completed in 104 seconds. It reproduced 192 baseline
flow fits at PA 95.5 degrees to 1e-7 km/s for joint, end_norm, peak_U
and peak_V. Job 1756762 stopped at a repeated exclusive file creation.
Its partial output is excluded. The corrected runner writes once after
all checks.

## Smaller QUMOND middle-ring errors at 256³

Each entry is the number of paired settings out of 32 where the QUMOND
velocity RMS over individual positions is lower than for baryons with
the prescribed NFW halo. The number in parentheses uses the four odd
harmonics instead. The last column counts individual fits out of 64
that improve on the uncorrected template for PA 95.5 degrees.

| Inclination | PA 89.7° | PA 95.5° | PA 101.3° | Improved at 95.5° |
|---|---:|---:|---:|---:|
| 46.5° | 0 (0) | 0 (0) | 0 (0) | 34 |
| 57° | 0 (0) | 0 (0) | 0 (0) | 64 |
| 63° | 16 (16) | 0 (0) | 0 (0) | 64 |
| 69° | 32 (32) | 31 (28) | 24 (24) | 34 |

At 69 degrees and PA 95.5 degrees, subtracting the mean pixel residual
reduces the QUMOND count to 28. The combined streaming and rotation
correction fails to improve 30 of 64 individual predictions there.
Even where QUMOND has a smaller error, the assumed flow can fail to
predict the middle ring better than the circular model. The 63 degree
split at PA 89.7 degrees requires a resolution check before interpretation.

## Method

We used the [photometric centre](../ddo168_light_1755630/README.md),
4.25 Mpc, stellar M/L = 0.5 and a 13.5 arcsec H I beam. Each trial rotates
both images and the H I sample coordinates, then deprojects them with
the same inclination. We recompute both fields in a periodic 32 kpc cube
with 256 cells per axis. QUMOND uses baryons alone with no imposed external
field. The Newtonian comparison uses baryons and a fixed spherical NFW
halo. Both enter as azimuthally averaged radial force profiles.

The angles test the [published kinematic position angle and its uncertainty](../ddo168_geometry_1755662/README.md)
and four [inclination choices](../ddo168_inclinations_1756144/README.md).
The physical rings remain at 1.24, 2.06 and 2.89 kpc. Their membership
changes with geometry. The central systemic velocity is 190 km/s. Each
orientation gives 32 matched analysis choices, using both map weightings,
four component selection variants, two smoothing lengths and two supports.

We repeat the [steady flow fit](../ddo168_steady_1756718/README.md) using
the inner and outer odd harmonics and test the middle ring. Joint is the
norm of the four middle harmonic errors. Pixel is the RMS of velocity
errors on all middle positions. Centred removes the mean error before
taking that RMS. Raw retains the same pressure correction and beam but
omits both the fitted affine circular correction and streaming. Improved
counts the individual fits with pixel below raw. Peak_U measures the
largest fitted in-plane radial amplitude within the sampled radial range.
The summary lists QUMOND wins in order of joint, pixel and centred.

These are correlated diagnostics of a single development galaxy. The
same spectra inform masking, intensity, component selection and pressure.
The position counts differ across geometries, so this scan does not
supply likelihoods for the orientation. Predicted gas motions are
conditional on the fit, with no independent measurement of radial flow.
No snapshots or backups were written.

[All fits](products/orientation.csv) · [Summary](summary.txt)
