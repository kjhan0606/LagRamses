# G451 rotation-curve slopes at the same proper radii

The two models can give different rotation speeds even when their
rotation curves have the same shape. For each adjacent pair of accepted
radii we measure the change in log speed divided by the change in log
radius. A constant factor in speed cancels from this slope. The
[comparison](../../tools/g451_rotation_shape.py) uses the stellar frames
and gas quality flags of the paired analysis. It does not join samples
across a missing radius or a reversal of the mean gas rotation.

## Synthetic control

The [test](../../tools/test_g451_rotation_shape.py) uses two thin discs
with identical velocities, viewed at 60 degrees from one azimuth. Each
has a rising rotation curve with a logarithmic slope of one. Gas at
0.75 and 1.25 times each reference radius contributes to the fit.
The emission weights are 9 to 1 in the first disc. Reversing those
weights in the second disc changes the projected slope difference
(second minus first) as follows.

| Proper radii (kpc) | Direct fit | Pixel grid | 0.5 kpc FWHM | 1 kpc FWHM |
| --- | ---: | ---: | ---: | ---: |
| 1–2 | 0.0000 | −0.0057 | −0.1937 | −0.1755 |
| 2–4 | 0.0000 | −0.0024 | +0.0307 | +0.0083 |

With the same weights in both discs all differences were zero.
Multiplying the second rotation curve by 1.12 left the direct slope
difference below 1e-12 in magnitude. The [three cases](controls.json)
show that a beam can induce a difference in slope at fixed intrinsic
kinematics. This example uses prescribed emission and gas motions.
It provides no measurement of a G451 galaxy or bound on the bias in
that galaxy. The existing [equal-acceleration comparison](../../tools/g451_equal_acceleration.py)
addresses a separate question because the two galaxies can reach
the same baryonic acceleration at different radii.

## Application

For each inclination, a sightline must resolve both ends of the interval
in the same sense as the gas. The beam comparison also requires that
sightline at all beam widths and in the direct fit. The stellar frames
set independent azimuths. The range spans all pairs of accepted azimuths.
Its limits describe the sampled orientations. Adjacent annuli may share
resolution elements.

The change in the slope of log rotation acceleration is twice the
change in the slope of log speed. To obtain the slope of the RAR
residual, subtract the slope of the empirical prediction for the
gas and stars. We omit this step across a change in the source window.
We also omit the relative force speed slope if the total relative
acceleration points outward at either endpoint.

The [projection script](../../tools/g451_l13_projected.sbatch) writes
`rotation_shape.json` and `rotation_shape_beams.json` for future runs at
this revision. The [isolated test run](tests.log) covered the projection,
the equal-acceleration analysis, and the radial slopes. Grammar accepted
the script in a [submission check](preflight.json). No new job was submitted.
The existing queue uses earlier revisions. For those outputs, use the
three verified JSON files from the same completed projection on Grammar
in a fresh analysis directory. The comparison reads no HDF5 data.

```sh
python -sB "$tools/g451_rotation_shape.py" "$src/stellar_rar.json" \
    "$src/projected_rotation.json" >rotation_shape.json
python -sB "$tools/g451_rotation_shape.py" "$src/stellar_rar.json" \
    "$src/projected_rotation.json" "$src/beam_rotation.json" >rotation_shape_beams.json
```
