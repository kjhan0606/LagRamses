# Do the highest gas densities occur in the same cells?

Grammar 1778686 projects the full-physics LCDM and QUMOND checkpoints
onto the same 256³ mesh. The sums in the 15,116-cell initial zoom
region reproduce the [earlier](../g434_fullphysics_pair_1767729/) and
[later](../g434_fullphysics_pair_1767891/) gas masses to relative
tolerance 1e−10. We rank the density contrast or the residual after
subtracting a Gaussian average over the entire periodic box. The kernel
extends to four standard deviations along each axis. Three direct sums
check each smoothed field. A parent cell spans 2.17 proper kpc at the
later epoch.

Each entry counts the intersection of the top 152 cells. The first
two columns compare models at fixed time. The last two compare the
same model across time. The two LCDM outputs come from separate fresh
integrations. The mask was selected in LCDM.

| Gaussian width in cells | z = 85.87 | z = 65.58 | QUMOND across epochs | LCDM across epochs |
|---|---:|---:|---:|---:|
| No subtraction | 0 | 0 | 123 | 136 |
| 1 | 1 | 1 | 94 | 123 |
| 2 | 2 | 3 | 108 | 130 |
| 4 | 1 | 0 | 83 | 131 |

At the later epoch only one of the 152 highest QUMOND densities
lies within one grid spacing of a top LCDM site before subtraction.
The counts after subtraction are 9, 14 and 0. The reverse counts are
3, 4 and 0 because nearest neighbours need not be unique. The raw
correlation is −0.201. Residual correlations range from 0.003 to 0.030.

All raw QUMOND contrasts in this mask are negative at both epochs.
These rankings describe relative concentrations within an underdense
region. They do not identify collapsed objects or gas trajectories.
The models start with different transfer functions and backgrounds.
The overlap alone cannot isolate gravity or establish significance.
The CSV also reports the top 756 and 1512 cells. Q and L denote the
two models, 0 and 1 the two epochs, and d their later minus earlier
fields. Distances are periodic Euclidean distances in parent cells.
