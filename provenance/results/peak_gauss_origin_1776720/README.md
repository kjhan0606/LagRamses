# Distances of gas sources contributing to the uniform acceleration

Grammar 1776720 replays the 256 pairs and all baseline, addition and
subtraction tests from 1776700. We convolve the periodic Green function
of the discrete Poisson operator with the same Gaussian (sigma 8 cells)
and take its centred gradient. A direct sum with this kernel over the
source cells within each cut gives the local contribution to the
smoothed Newtonian acceleration at the centre. Subtracting it gives
the vector due to the exterior cells. At 20 cells a separate Fourier
convolution with the interior kernel masked checks the split. We also
repeat that cut without smoothing the Newtonian field.

At fixed density, we subtract each vector uniformly throughout the
QUMOND flux calculation. This preserves the tidal field. We measure the
ratio of the QUMOND and Newtonian gas monopoles at 2 and 4 cells as in
1776700. Groups and pairs stay fixed to the original smoothed field.
origin.json reports paired high minus low medians and counts out of
256. In origin.npz the first axis alternates high and low sites.

| Subtracted component | Median paired difference at 2, 4 | High smaller at 2, 4 |
|---|---|---|
| None (1776700) | -1.707, -1.662 | 250, 250 |
| Within 8 | -1.710, -1.669 | 251, 251 |
| Beyond 8 | -0.073, -0.034 | 137, 133 |
| Within 20 | -1.852, -1.756 | 253, 251 |
| Beyond 20 | -0.089, -0.073 | 134, 134 |
| Beyond 20 without field smoothing | -0.078, -0.064 | 135, 133 |

The median paired difference nearly vanishes when we subtract the
central acceleration produced by distant cells. It persists after
subtracting the contribution from nearby sources. The two groups were
defined using the smoothed field, so this within-sample decomposition
is a mechanism check. An independent sample is required for inference.

All distances are periodic L8 cell distances. The offsets only remove
the central uniform component. The spatially varying forces from the
same gas remain. This experiment cannot establish a late-time RAR or
the effect of removing matter from a self-consistent evolution.
