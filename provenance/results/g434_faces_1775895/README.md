# Group 434 gas redistribution at the outer refinement interface

Grammar 1775895 used the QUMOND and Newtonian baryon checkpoints
at z = 94.52 and 85.87. For each L8 cell we verified the child flag
against L9 grid positions. The four maps agree. Of 25,888 refined
L8 cells, 15,116 belong to the original target mask, which lies
entirely inside the refined region. The target mask therefore
understates the volume with refinement.

There are 6,328 faces between refined and unrefined L8 cells. At
6,326 faces the next cell on each side has the same refinement status
as its neighbour on that side. We sample four consecutive L8 cells
normal to each such face, from the refined side to the coarse side.
We average gas density over all descendant leaves by volume. We
then subtract the earlier gas density contrast from the later value
at each position. Each step below is the spatial first difference
of that time change, in the outward direction.

| Field | Interior RMS | Interface RMS | Exterior RMS | Interface / pooled flank RMS |
|---|---:|---:|---:|---:|
| QUMOND | 5.460e-5 | 1.380e-4 | 4.531e-5 | 2.751 |
| Newtonian baryons | 6.856e-6 | 1.561e-5 | 6.665e-6 | 2.309 |
| QUMOND minus Newtonian | 4.815e-5 | 1.232e-4 | 3.910e-5 | 2.810 |

Mean steps are positive across the interface and negative on both
flanks in all three rows. The excess subtracts the average of the
two flank steps from the interface step. This removes any quadratic
trend in the four samples. Faces can share cells and the target was
selected in LCDM. The ratios do not isolate a discretization error.
The matched control evaluates identical positions on uniform grids.
The archive includes the coordinates and time changes in stencils.npz.
