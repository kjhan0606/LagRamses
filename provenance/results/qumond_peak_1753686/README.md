# Extent of refinement around the synthetic peak

Grammar 1753682 stopped at an incorrect expectation of an L4 peak. The actual maximum is L5 at all three epochs. Grammar 1753686 used its measured centre, with the AGN heating switch off. Each trial copied the original coarse partition density onto a face-balanced nested mesh, then averaged accelerations back onto that original partition. The unchanged partition reproduced both earlier uniform reference comparisons. In peak.json each pair gives Newtonian then QUMOND relative RMS against 64³ and 128³ respectively, normalized to the projected 128³ RMS. Widths count neighbouring L5 cells per side in a cube. The first width sets L5 coverage and the second sets the L6 region within it.

| Widths | Leaves | QUMOND difference from 128³ |
| --- | ---: | ---: |
| Original | 778–974 | 12.28–12.66% |
| 4 | 1765–1835 | 5.92–6.00% |
| 4, 0 | 1772–1842 | 5.30–5.39% |
| 4, 1 | 1954–2024 | 4.43–4.54% |
| 4, 2 | 2640–2710 | 4.37–4.48% |
| 4, 3 | 4166–4236 | 4.40–4.51% |

Extending L6 to the adjacent cells helped more than extending it farther. The differences between the last three choices are smaller than the roughly 1% shift of the uniform reference. This static calculation does not establish an optimal refinement criterion or disc accuracy.
