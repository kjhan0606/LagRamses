# Native gas velocity gradients

Grammar 1776841 reads the physical velocities from the native leaf cells.
See ../peak_strain_1776826 for the expansion estimator. The coordinates
in sites.tsv give offsets in cells from the registered position. The two
last columns describe the fraction of internal peculiar kinetic energy
in rigid rotation and isotropic radial flow. The sign of the latter
motion is given by inward_kms (positive inward).

The LCDM uniform parent reproduces the six measurements at two cells
for index 11234 in l_l_2.npy from 1776826. The isotropic rates at two
and four cells are 0.935 and 0.958 times H respectively. This verifies
the uniform limit. The AMR coverage and the fine-scale signal require
the actual zoom data.

Grammar 1776853 and 1776854 use a 7 by 7 by 7 grid centred on l_PP,
spacing 16 L14 cells, and radii 8 and 16 L14 cells. We exclude any
aperture intersecting a leaf coarser than L14. The LCDM zoom targets
z ~ 49. The QUMOND test uses step eight near z ~ 99. These are separate
diagnostics at different epochs.
