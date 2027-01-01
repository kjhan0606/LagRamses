# Observing the first G451 disc in each cosmology

A disc can appear in either simulation before a rotation curve is
measurable in the other. The [paired analysis](../../tools/g451_sky_rotation.py)
requires streaming gas in both stellar frames before it fits velocities
along the line of sight. The [individual measurement](../../tools/g451_disc_context.py)
allows us to describe a resolved disc during this interval. The paired
criterion for comparing cosmologies stays in force.

## Selection and measurement

The original G451 analysis follows gas tagged in the initial zoom.
We use its selected stellar association and test whether the spin
axis remains defined when any one star is omitted. We exclude radii
with native quality flags, including enclosed coarse CDM particles.
For ΛCDM the lower bound on the number of fine CDM particles inside
the bracketed halo radius must reach one million. This CDM count is
undefined for the baryon-only QUMOND run. A QUMOND measurement here
still needs a separate resolution study.

At each accepted pair of adjacent radii, the gas must rotate in the
same direction. We require declining baryonic acceleration on the three
source meshes and use their common range below 1.2 × 10⁻¹⁰ m s⁻².
The two radii must use the same source window. If one simulation has
no usable radii, we project the other on its own. If both have usable
radii, we read the existing projections. Each sightline must have
resolved fits with the same sense of rotation as the native gas at
both endpoints. We use cool hydrogen mass to weight the projected
velocities. The calculation assumes the measured stellar geometry
and a beam of zero width.

We compare the endpoints and logarithmic midpoint with [SPARC](../g451_sparc_1919315/).
Each observed galaxy must cover the whole interval on a continuous
branch. We interpolate log acceleration before subtracting the empirical
RAR. For each position angle and source mesh we subtract the inner
residual from the outer one before taking the median. This keeps the
two measurements on the same curve. An uncovered interval has no
observational offset. A high-redshift disc can differ from the local
sample in many ways. Its offset alone cannot distinguish the force laws.

## Registration

[Grammar job 1923924](submission.txt) follows the stellar census 1923832
at redshift 29. It checks the [preceding record](../g451_stellar_watch_1923742/)
and the new writer IDs. At each verified step the analysis follows only
the next registered stellar census, ending when the upstream sequence
ends. No integration depends on this job. The analysis uses one CPU,
4 GiB and at most 30 minutes. It creates no RAMSES outputs or backups.

The [two archived censuses](verified.json) at redshifts 48.982 and 39
have zero active stars, hence no measured rotation intervals. The
[94 software tests](test.log) include synthetic discs in either model
alone, comparison with the paired result, missing radial coverage,
coarse particles, a change of spin axis and a modified input file.
The [isolated tests](tests.txt) use the modules staged by the batch
script. The branch with live stars remains untested on a formed G451
galaxy. The first pending result will be written to
`/gpfs/kjhan/RAR_QUMOND/analysis/g451_disc_context_1923924/summary.json`.
