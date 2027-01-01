# How far does gas rotate about the stellar spin axis in G451?

We measure the mean azimuthal velocity in the stellar midplane. We use
the proper radial rms speed, including cosmic expansion, and the azimuthal
dispersion as independent comparisons. The absolute mean azimuthal
velocity must exceed both. We require two or more consecutive radii with
the same direction of rotation in each galaxy. Each radius must span
at least two of the widest gas cells sampled on its ring. All samples
must lie outside the central cell.

A positive inward radial force is required to infer a circular speed.
The gas can nevertheless show coherent azimuthal motion at radii where
a force is outward or the baryonic force grid is too coarse for an RAR
measurement. The [stellar-frame analysis](../../tools/g451_rotation_extent.py)
gives the outermost sampled radius of each interval and marks isolated
radii separately. If the gas rotates out to the last measured radius,
the sampled radii give no location for an outer edge. The report
preserves the original RAR exclusions at every radius. The comparison
criteria for the simulation controller, the projected fits and stellar
spin stability stay unchanged.

## Checks

The [controlled test](../../tools/test_g451_rar_epoch.py) reverses the
force in one synthetic snapshot while leaving its velocities fixed.
The rotation interval still spans 2.4, 3.4 and 4.4 proper kpc, and no
common RAR sample survives. These are artificial data. For the
[actual G451 outputs](../g451_inner_rar_1910616/) at redshift 48.9821,
the [result](starless.json) has no stellar frame in either model.
Three verified tables from jobs 1910142, 1910200 and 1910616 return
the same answer for this one snapshot pair.

New versions of the analysis write the result to
`stellar_frame_gas_rotation` in `pair.json`. Existing jobs, including
the descendants of 1923299, use a fixed revision. To read their tables,
run the following on a Grammar compute node. The older resolution flag
combines the gas and source grid tests. If that test fails without
a separate gas cell width, the report labels the ring
`gas_resolution_unconfirmed` and excludes it from the interval.

```bash
set -eu
cd "$epoch"
test ! -e FAILED
grep -q '^G451_RAR_EPOCH_VERIFIED ' COMPLETE
grep -Fxq "$(sha256sum pair.json)" artifacts.sha256
/home/kjhan/miniconda3/bin/python -sB "$tools/g451_rotation_extent.py" --stellar pair.json
```
