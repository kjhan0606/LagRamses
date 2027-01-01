# Does the order of the two G451 accelerations depend on the beam?

We compare the sign of the QUMOND minus ΛCDM difference in log
rotation acceleration at fixed baryonic acceleration. A finite beam
can [alter the inferred slope](../g451_rotation_shape_20270102/) when
the gas in two galaxies emits at different radii. The earlier
[joint test](../g451_force_ordering_1921136/) used direct projections
at both resolutions. The [revised measurement](../../tools/g451_joint_rar.py)
also compares each projection on a sky grid before smoothing and
after smoothing with Gaussian beams of 0.5 and 1 proper kpc FWHM.

The [observer](../../tools/g451_first_rar_observer.py) checks the L13
beam product against the original projection manifest. The L12
projection now accumulates the beam maps while reading the same gas
cells as the direct measurement. The grids must have the same pixel
size. At each common inclination we vary the azimuth independently
for each galaxy and resolution. Each selected direction must give a
resolved fit in the same sense as the native gas at both ends of its
radial segment for all four projections.

## Reading the result

In each eligible interval of `joint.json`, `beam_ordering` gives the
sign intervals for the matched directions. The intersection across
projections uses the [linearity of each track in log acceleration](../../tools/g451_force_ordering.py).
It accounts for all three baryonic grids and both zoom resolutions.
The two fields answer different questions.

- `matched_open_intervals_gbar_m_s2` uses only the directions available
  throughout. A null interval for one sign means there is no open
  interval where all these tracks have that sign.
- `full_support_open_intervals_gbar_m_s2` also requires every direct
  sightline at the shared inclinations to survive. The entire field is
  null if any are lost. If no inclination survives, the status is
  `no_common_beam_sightlines`.

The same sign tests apply after subtracting the force difference
on the ΛCDM baryon distribution. The separate `rotation_shape`
measurements use the same proper radii in the two models. Neither
test changes the decision to resume the zoom. Agreement among these
projections cannot establish the statistical significance of a
signal or exclude systematic errors in the assumed disc geometry.

## Synthetic tests and registration

The [controls](controls.json) use prescribed projected velocities.
The table gives the open interval in log10 of baryonic acceleration
in m/s² where QUMOND exceeds ΛCDM for every direct and rasterized
track. These are software tests. We have no measured stellar
rotation curves from G451 at this stage.

| [Input](controls.py) | Common interval |
| --- | --- |
| Identical direct and raster fits | (−10.49, −10.01) |
| Halve only the L12 QUMOND fitted speeds at 1 kpc FWHM | None |
| Opposite gradients in the two L13 smoothed contrasts | (−10.37, −10.11) |

The [125 tests](suite.txt) and [two native reader tests](reader.txt)
passed. The [isolated batch rehearsal](staged.txt) exercised 35 tests
and verified the restart script selection. Grammar accepted the
[registration](preflight.json) and now has one [waiting job](binding.json),
1921545 after 1921447. Its predecessor 1921451 had [zero execution
time](accounting.psv). All eight upstream jobs have identical dependencies
[before](before.psv) and [after](after.psv). The registration uses
one CPU and 2 GiB for up to ten minutes. The later measurement uses
the existing one CPU, 8 GiB and two hours. Its runtime with a full
galaxy has yet to be measured. No simulation outputs were added.
