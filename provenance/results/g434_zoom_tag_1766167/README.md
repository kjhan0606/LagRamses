# Origin bounds from the live Group 434 QUMOND refinement tag

Grammar job 1766167 read the two verified QUMOND checkpoints at
coarse steps 8 and 24, z = 97.4955 and 94.5215. The runner
verified the checkpoint manifests and original level-tag inputs.
It wrote a small JSON table and created no simulation snapshots.

The conserved gas scalar records the mass-weighted mean of the
initial level, with initial tags in {8, 9, 10, 11, 12}. A single
mean cannot identify individual provenance fractions after mixing.
For mean level L, the initially refined fraction lies between
(L−8)/4 and min(1,L−8). The initially level-12 fraction lies
between max(0,L−11) and (L−8)/4. These intervals treat each cell
independently and impose no additional distribution of the origin
labels. No sampled gas had a tag beyond the tolerated numerical
interval. Global gas mass and global tag moment change by less
than 8e-15 in relative terms between the two checkpoints.

| Bounded origin statistic | Step 8 | Step 24 |
|---|---:|---:|
| Initially refined gas presently outside the fixed level-8 mask | 18.808–42.617% | 18.810–42.619% |
| Initially level-12 gas presently at level 12 or finer | 73.469–99.999% | 73.466–99.995% |

The fixed analysis mask and the set of parcels labelled by their
initial grid level are different selections. Gas outside the mask
can have been tagged there initially. The outside-mask interval
therefore supplies no displacement fraction. The early estimates
also do not measure particle counts, halo membership, or the
resolution of later collapse.

Grammar job 1766168 is scheduled after the next live QUMOND output
from job 1765622. It will compare steps 24 and 72 under the same
provenance bounds.
