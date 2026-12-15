# Group 480 initial noise registration

Grammar 1758481 at 59fb6870 read the four completed cache files of the L11 IC job 1758457 while MUSIC was generating the fields. The input cache hashes and the convolution layout agreed before and after sampling. The [check](../../tools/g480_phase.py) uses the 2,930 [five-radius cells](../ngc1744_regions_1758353/README.md) at z = 49 before displacement. Absolute offsets accumulate the logged parent offsets with a factor of two at each refinement. The white noise files use xyz ordering.

Across 23,440 L9 locations, the correlation with the [periodic 512³ reference](../dwarf_parent_ic_1754998/README.md) is 0.999474. Shifting the zoom sample one cell along x gives 0.005342. The relative RMS discrepancy is 0.032425. A common seed and nearly unit correlation still allow changes in the realization.

| Refinement | Child samples | Correlation with parent | Parent shifted one cell in x |
|---|---:|---:|---:|
| L8 to L9 | 23,440 | 0.72572 | 0.04353 |
| L9 to L10 | 187,520 | 0.72216 | 0.05942 |
| L10 to L11 | 1,500,160 | 0.72547 | 0.05025 |

The child statistic sums each octet and divides by √8. This real-space average differs from MUSIC's Fourier replacement of coarse modes. The check tests relative registration only. The [paired diagnostic](../../tools/g480_pair.py) compares noise across runs at the same levels and compares equal-volume averages of the eight L12 children with L11 density, displacement and velocity. Subtracting each L8 cell mean also tests local differences that bulk flows can hide. Neither statistic establishes late-time convergence.

[Measurements](phase.json) · [Convolution layout](grid.log) · [Inputs](parents.sha256)
