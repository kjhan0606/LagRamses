# Recovery on velocity fields excluded from score fitting

The [original selection](../mhongoose_centres/README.md) still fails.
The separate test of [fixed velocity scores](../mhongoose_transfer_1752407/README.md)
is conditional on the infrared origin. Use NGC 7424 and ESO 300-G014.
ESO 302-G014 has no score. Do not inspect observed velocities, change
the original support, fit new weights, or choose an origin from the results.

Generate new fields at stellar M/L 0.6 on a 512 cubed mesh in the 64 kpc
periodic box. Keep the scale heights, source masks, and two tracer maps.
Use the full QUMOND solution. Compare the Newtonian rays to the sum of
the stored gas field and 1.2 times the stellar field at M/L 0.5. Evaluate
both raw and origin-subtracted accelerations. Compare QUMOND with nominal
NFW, then with NFW and DC14 at the nominal settings and at the four
combinations of stellar offsets ±0.075 and concentration offsets ±0.055
dex, then with all ten haloes plus local RAR and the symmetric curve.
Use the corresponding frozen combined contrast in each test. Retain
the original DC14 extrapolation and report the influence of radii
outside the fit interval. Predictions on the same images at intermediate
masses test interpolation and do not constitute an independent galaxy sample.

Inject an error in the extraction centre only. Keep the physical forces,
rotation sense, and emitters fixed. Translate the entire set of apertures
on the sky by 0, 0.25, 0.5, 1, 2, and 4 arcsec. Test eight directions at
45 degree intervals east of north for each nonzero radius. Test the
published ring centre separately. Recheck positive H I support and
positive inward accelerations for all contributing emitters and all
retained triplets including rings with zero net weight. Report a missing
comparison separately from a wrong prediction. A single failed case
precludes a guarantee for the whole set.

For Gaussian centroid errors with rms of 0.25, 0.5, 1, and 2 km/s, use
the correlation from common beam overlap. Record the exact probability
of correct classification for each case without streaming. For a
stress test add independent random phases of the three radial m=1 bands
in each of the two velocity components at fixed amplitude 2 km/s per
band, with centroid rms of 1 km/s. Simulate 4096 draws per case with
fixed seed 20261215. Include a noise-only simulation as a check.
Use the smallest conditional recovery probability on each side of each
decision boundary. Report the full set of offsets. No amplitude or noise
level estimates an observed error. The test omits pressure, spectral
masking, and uncertainty in the physical centre and inclination.
