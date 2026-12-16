# Source of the spatial force discrepancy in the FDM patch test

Grammar 1766041 analyzed existing snapshots from the three
matched AMR histories in [Grammar 1766018](../fdm_amr_spatial_1766018/).
It ran no evolution and wrote no new snapshots. The archived
combined-source force comparisons were reproduced exactly.
Slurm reported exit 0 and the input and artifact checksums passed.

The periodic Poisson operator acts linearly on the gas and
FDM densities deposited on the common 128³ analysis grid.
For each pair of resolutions, let `e_g` and `e_f` be the
differences between the force changes arising from gas
and FDM, respectively. The squared RMS of their sum is the
sum of their individual mean squares and twice their mean
dot product. The table reports each term as a fraction of
the squared RMS of the combined difference.

| Boundary region, base 64³ versus 128³ | Gas term | FDM term | Cross term |
| --- | ---: | ---: | ---: |
| Fine interface, full field | 0.65% | 98.51% | 0.84% |
| Coarse interface, full field | 2.08% | 79.82% | 18.10% |
| Fine interface, Fourier radii ≤8 | 0.21% | 95.93% | 3.86% |
| Coarse interface, Fourier radii ≤8 | 0.30% | 95.02% | 4.68% |

The FDM term includes the HJM density on the coarse mesh
and the wave density on the refined mesh. The decomposition
identifies the density source of the reconstructed force
difference. It does not isolate the cause within the FDM
evolution, the interface treatment or the initial spatial
representation.

The full-field discrepancy between force changes is 0.603%
on the fine side and 0.433% on the coarse side when divided
by the finest run's final acceleration RMS. Comparing the
final accelerations directly gives 1.338% and 1.027%,
respectively. Both pairs of percentages use the same reference
norm. The triangle inequality then bounds the RMS difference
between the initial accelerations below by 0.735% on the fine
side and 0.594% on the coarse side in units of that same final
force norm. These are regional RMS comparisons of this fixed
periodic test. They do not measure the uncertainty of a galaxy's
rotation curve or a difference between native Poisson solvers.

[Measured source and force norms](sources.json).
