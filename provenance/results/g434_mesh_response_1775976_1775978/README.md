# Mesh dependence of the early Group 434 gravity comparison

Grammar 1775976, 1775977 and 1775978 used the verified
[uniform runs](../g434_uniform_pair_1775968_1775969/) and matched
zoom fields between z = 94.52 and 85.87. Both gravity models
contain baryons alone. The L8 inputs agree. Only the zoom supplies
finer IC fields and the hierarchy changes between the two designs.
The estimates below measure their joint influence. A resolution
sequence with fixed initial modes would be required for convergence.

## Integrated and smoothed signals

The initial mask loses 0.03375% of its gas in the QUMOND zoom
and 0.03369% in uniform QUMOND. The corresponding Newtonian
losses are 0.003933% and 0.003927%. Gas moves out in all four cases.

At each centre take the change in gas contrast averaged within R
minus the same change averaged within 2R. For this quantity let
Z and U denote QUMOND minus Newtonian on the zoom and uniform
meshes. Job 1775977 reports RMS(Z − U) / RMS(Z) as mesh_interaction.
This compares the fields at fixed positions, including sign changes.
Job 1775976 also isolates the change of QUMOND alone with mesh.

| Baryon mass in solar masses | Box RMS(U) / RMS(Z) | Box mesh interaction | Initial mask centres | Outside centres crossing mask |
|---:|---:|---:|---:|---:|
| 1e9 | 0.99173 | 11.02% | 6.01% | 38.99% |
| 1e10 | 0.99817 | 2.47% | 4.81% | 6.50% |
| 1e11 | 0.99977 | 0.42% | 1.13% | 0.90% |

The last three columns use the same relative difference on each
subset. The mask marks initial target cells, not the full refined
region. At 1e10 solar masses 9.69% of mask centres have opposite
signs but they account for only 0.00517% of the sum of Z squared
in the mask. Close agreement in RMS can hide local disagreements.

## Actual L8 to L9 interface

Job 1775978 repeated the [four-cell comparison](../g434_faces_1775895/)
at the same 6,326 locations on the uniform mesh. The ratio of the
RMS step across the middle pair to the pooled RMS of the two flanks
changes from 2.751 to 0.969 for QUMOND and from 2.309 to 1.123 for
Newtonian baryons. For their difference the ratio falls from
2.810 to 0.975. After subtracting the mean of both flanking steps
from the central step, the RMS of the gravity difference falls
from 1.6194e-4 to 1.0415e-6.

The sharp feature depends strongly on mesh design. Do not use it
as evidence of a physical enhancement. The larger apertures give
a more reproducible early redistribution signal, but their centres
overlap and the box is dominated by unrefined cells. These checks
do not establish halo formation, disc dynamics or a RAR prediction.
