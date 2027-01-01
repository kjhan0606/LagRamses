# Low baryonic accelerations in the original G451 zooms

The gas can rotate about a stellar spin axis even when a fit to the
projected velocity field fails. We now measure the common acceleration
range of the two intrinsic rotation curves independently of any fits.
The [calculation](../../tools/g451_equal_acceleration.py) uses adjacent
resolved rings with consistent rotation in a single source window.
The Newtonian acceleration of gas and stars must decline outwards on
all three reconstruction meshes in both galaxies. The radial intervals
can differ between the galaxies.

The [epoch report](../../tools/g451_epoch_contrasts.py) gives bounds in
m s⁻² below 1.2 × 10⁻¹⁰ m s⁻² and the total logarithmic width in dex.
Overlapping intervals count once. Disjoint intervals leave a gap.
Each projected inclination has a separate union over the accepted
azimuths. No single sightline need span the full union. The individual
segments, sightlines and acceleration samples remain in the report.
A failed projection gives null projected coverage and stores the
intrinsic comparison under `equal_acceleration.intrinsic_only`.
An empty list indicates no shared projected interval after evaluation.
Neither outcome counts as a projected detection.

At step 621 (redshift 48.982), [the two original zooms](../g451_rar_epoch_1910200/pair.json)
had no stars. The [replay](updated.json) yields no stellar frame or
rotation interval. All previous numerical fields and status codes agree
with the [earlier results](../g451_epoch_contrasts_1910200/epoch_contrasts.json).
The [80 regression tests](tests.txt) and [three projection tests](projection.txt)
include synthetic profiles with overlapping accelerations at disjoint
radii, no common inclination and a failed projection. No new snapshots
were needed.

The controller 1923299 uses revision e7331a832. The changes apply to
future submissions from the updated source. For earlier outputs use
the [verified epoch files](../g451_epoch_contrasts_1910200/) on Grammar.
The integration and the criteria for stopping at a projected detection
are unchanged.

```sh
set -eo pipefail
sha256sum -c bundle.sha256
python -sB ../../tools/g451_epoch_contrasts.py ../g451_rar_epoch_1910200/pair.json \
   ../g451_epoch_contrasts_1910200/projected_rotation.json | cmp - updated.json
```
