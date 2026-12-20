# Testing the effect of H I intensity on a projected rotation signal

## Which observations are available?

We checked the [two fields](results/rar_p2_controlsky_1796828/identities.csv)
that contributed most to the [false detections of structure](wallaby_field_sensitivity_2026-12-21.md)
in our smooth NFW tests. The DR1 H I centroids lie 6.47 arcsec from
NGC 4653 and 2.71 arcsec from NGC 4668. The two DR1 headers give
30.13 × 30.03 arcsec beams. Among 80 WALLABY DR2 high resolution
sources the nearest entries are 4.49 and 4.21 degrees away.
[Archive metadata and VLA lead](results/wallaby_beam_metadata_2026-12-21/README.md)
document the searches. We have not obtained a second image of either
target. The following galaxies are a separate check of the measurement
procedure. No observed spectra or velocity maps enter this work.

## Comparison at two resolutions

The earlier imaging screen provided three galaxies with both
[12 arcsec](results/wallaby_dr2_mom0_inputs/files.csv) and
[30 arcsec](results/wallaby_dr2_standard_mom0_inputs/files.csv)
integrated brightness maps. They come from [WALLABY DR2](https://wallaby-survey.org/data/data-pilot-survey-dr2/).
These maps can share instrumental errors. A higher resolution map
already includes beam smoothing, noise and source selection. Its
role is to provide a spatial reference for the relative weights
of gas inside a larger beam.

[Grammar 1796819](results/rar_p2_pairsky_1796819/summary.csv)
checked the six hashes, celestial coordinates and elliptical restoring
beams. We converted Jy Hz per beam to Jy Hz per square arcsecond.
We evaluated a Gaussian kernel K on the true pixel positions using
the difference between the coarse and fine beam covariance matrices.
We used a five standard deviation cutoff and required more than
99.5 per cent kernel coverage on the fine grid.

We use the high resolution catalogue centre, the shape of the dominant
positive component at low resolution and an initial radial profile
from this component. Let R denote elliptical radius in coarse beam
units and θ the azimuth in that ellipse. For a trial brightness I
we form K(Iu) / K(I), with u = 100 tanh(R / t) cos θ km/s.
The amplitude is arbitrary and scales all reported errors linearly.
The reference uses the positive part of the 12 arcsec map for I.
This ratio tests the contribution of spatial structure between the
two resolutions. Assigning u to the already smoothed image cannot
reconstruct the original spectral cube.

We apply the multiplicative update using the transpose of K and the
ratio of observed to predicted intensity, accounting for pixel area.
In the second variant we restore the original sum in each half-beam
annulus after every update. We fit within five coarse beams and
evaluate the intensity-weighted rms difference within three beams.
We require that at least half of the kernel weight covers positive
fine pixels and repeat the check at 80 per cent. The geometry is a
photometric approximation. We do not infer a disc inclination or a
rotation speed from this test.

[Grammar 1796828](results/rar_p2_controlsky_1796828/transfer.csv)
repeated the initial test, including its [ring dipoles](results/rar_p2_pairsky_1796819/rings.csv).
It then changed only the image driving the update, replacing the
observed coarse image by the fine image convolved with K and scaled
to the same total brightness on the fitting pixels. The initial
profile, positions, masks, reference and final weights stay fixed.
We checked that the two calculations agree before the first update.

![Observed and matched images](results/rar_p2_skyfig_1796836/transfer.png)

[PDF](results/rar_p2_skyfig_1796836/transfer.pdf). The top panels
show the norm of the difference between predicted and fitted map
divided by the norm of the fitted map. The bottom panels compare
each prediction to the same 12 arcsec reference in the test field.
We use t = 1 and allow the radial profile to change.

| Galaxy | Observed input, rms after 1 → 8 updates (km/s) | Smoothed input, same test (km/s) |
|---|---:|---:|
| NGC 4808 | 0.90 → 0.75 | 0.97 → 0.35 |
| PGC 045650 | 1.30 → 2.07 | 1.47 → 0.53 |
| NGC 5054 | 1.31 → 1.19 | 1.28 → 0.67 |

For PGC 045650, the map residual drops from 21.66 to 4.68 per cent
while the rms difference in the probe increases. Even after a single
flux rescaling the smoothed fine image differs from the observed coarse
image by 26.04 per cent in relative norm. The change of sign in the
test shows that this disagreement matters. We cannot isolate the
effects of sensitivity, masking, calibration and sky structure from
this pair alone.

[Grammar 1796836](results/rar_p2_skyfig_1796836/changes.csv)
compared one and eight updates for t = 0.5, 1 and 2, both coverage
cuts and both treatments of the radial profile. In all twelve variants
for PGC 045650 the probe error grew for the observed input and fell
for the smoothed input. These variations use the same data. In both
other galaxies the error fell from one to eight updates in all
variants. The three objects passed earlier spatial support checks.
They are neither a representative sample nor direct measurements of
the errors in NGC 4653 or NGC 4668.

Do not choose the number of brightness updates solely from the
integrated intensity residual. A comparison of gravity models needs
a separate constraint on the distribution of H I within a beam.
The exercise leaves the observed rotation curves blinded.
