# Motion allowance for fine-centred stars

Grammar 1776997 revisited the frozen mesh in ../peak_cloud_cover_1776976.
Of 107952 stars, 58194 had centres on L8. The sink was also on L8.
For each centre we expanded the assignment cube in each direction by
the specified travel allowance. We counted any positive-volume overlap
with a cell wider than the original cloud. These are potential failures
over a cube of possible displacements, independent of velocity.

| Cloud side in L8 cells | At rest | Half-cell allowance | One-cell allowance |
|---|---:|---:|---:|
| 1 | 0 | 34 | 378 |
| 2 | 0 | 0 | 0 |

The sink passed every check. All 47971 failures for a stationary two-cell
cloud in the full population had centres outside L8. These samples use
the current level of each centre. Their birth levels are unknown.

Test two-cell widths first with births restricted to the finest level.
Before each drift and coarsening, protect all cells within the cloud
plus travel allowance down to at least the penultimate level. Repeat
this test after migration. Existing particles can leave the birth region.
This static test does not demonstrate successful evolution or cover all
possible AMR topologies. See ../peak_cloud_sampling_1776956 for the
corresponding trial spatial resolution.
