# Sensitivity to the initial Group 434 refinement mask

Grammar 1775815 repeated the [Newtonian baryon comparison](../g434_compensated_1775802/)
with nominal box and baryon parameters as in the [LCDM comparison](../g434_compensated_1775808/).
We count every parent cell whose volume intersects the sphere of
radius 2R. Periodic convolution gives an integer count of those cells
in the initial mask for each centre. The four disjoint regions in
summary.json exhaust the grid and reproduce the summed squared
QUMOND minus Newtonian difference. The mask marks initial refinement.
It does not trace every AMR level boundary in the evolved solution.

| Baryon mass | Centres fully inside | Inside RMS ratio | Crossing, centre inside | Crossing, centre outside | Fully outside | Crossing share of squared difference |
|---:|---:|---:|---:|---:|---:|---:|
| 1e9 | 3819 | 50.19 | 127.34 | 19.29 | 19.41 | 20.29% |
| 1e10 | 86 | 14.22 | 108.72 | 52.34 | 29.04 | 18.84% |
| 1e11 | 0 | undefined | 53.37 | 20.62 | 14.50 | 17.91% |

All ratios compare RMS changes in compensated gas contrast.
At 1e10 solar masses, 15,030 of 15,116 mask centres have outer
spheres crossing the boundary. The pooled ratio of 108.55 cannot
represent an interior response. The 86 interior apertures overlap
strongly. At 1e11 the mask cannot support this interior test.
Selection, physical environment and resolution vary together.
A common-resolution rerun or a larger refined buffer at fixed
coordinates would test how much of the difference is numerical.
