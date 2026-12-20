# Combining outer rings in m11b

Use the [matched radii](fire_host_pairs_2026-12-21.md) to ask how often
an acceleration rise or decline could be detected in one mock image.
This is exploratory. We have already inspected the noiseless signals.
The primary contrast averages outer minus inner speed divided by
the image response to unit speed at 9 kpc with constant acceleration.
Include all 232 pairs that survived the two 0.25 kpc shifts with equal
weight. Use only pairs with both rings passing the earlier coverage cuts
on that noisy image. Report the surviving counts. Controls are the
selected 9.625 and 11.75 kpc pair and the earlier 7.75 and 10.25 kpc
pair. Require the former to reproduce the earlier reduction.

Compute the signed linear weights across all common rings first,
then propagate the noise through one sky mask per contrast and the
beam. This includes correlations between overlapping apertures and
repeated uses of the same pixels. Use the same 128 draws, eight views,
two beams and two brightness levels as before. Condition on the observed
brightness. Withhold opposite views together and set each tail at 2.5%
from the other six. Report support and the actual noise counts as well
as Gaussian probabilities. Compare on common images.

Calibrate on the old 55 km/s constant acceleration control. Repeat with
the empirical RAR and the local simple function on the known baryonic
field as separate nulls. Include native velocities and both circular
fields. The latter comparisons probe whether a rise could be explained
by the residual mismatch in baryonic acceleration. They condition on
the true mass distribution and the simulation geometry. They cannot
establish a population effect or distinguish arbitrary halo profiles.
