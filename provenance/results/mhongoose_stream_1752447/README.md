# Sensitivity of predicted opposite-side velocities to non-circular motion

Grammar 1752447 completed on grammar107 in 4 s. Before testing the
[fixed scores](../mhongoose_transfer_1752407/README.md), the run
reproduced the symmetric velocity control through both tracer maps
at each infrared origin. The per-case velocity distances reproduce
the earlier minimum clearance for every score. No observed velocities
or snapshots entered the run.

The table gives the first possible contact with the fixed threshold
in km/s per component. Both force meshes and both frames enter.
Each control family uses a separate score selected before the
[streaming analysis](../mhongoose_stream/README.md).

| Galaxy | Controls | Coherent | Three bands | First contact for three bands |
| --- | --- | ---: | ---: | --- |
| NGC 7424 | Nominal NFW | 16.068 | 14.446 | NFW |
| NGC 7424 | 18 haloes | 14.485 | 12.983 | NFW |
| NGC 7424 | Haloes, local RAR, and smooth rotation | 8.267 | 3.443 | Local RAR |
| ESO 300-G014 | Nominal NFW | 6.379 | 1.996 | NFW |
| ESO 300-G014 | 18 haloes | 5.680 | 1.697 | DC14 |
| ESO 300-G014 | Haloes, local RAR, and smooth rotation | 0.655 | 0.182 | Local RAR |

The empirical prediction reaches the broadest decision boundary
first in both galaxies on the 125 pc mesh and r10_t00 map. The
limiting case uses subtraction of the acceleration at the origin
in NGC 7424 and the raw field in ESO 300-G014. The conditional
NGC 7424 score tolerates larger perturbations in the adopted basis.
The two scores use different weights and inclinations. An amplitude
is an upper bound per radial and tangential component in the disc,
distinct from a line-of-sight centroid error or a measured flow.

No score covers both centres and both frames. ESO 302-G014 lacks
common coverage. Published geometry, fixed beams, and a circular
baseline limit the result. The analytic perturbations test only
one family of gas motions and cannot show observational discrimination.
See the [summary](products/limits.csv) and [all cases](products/cases.csv).
