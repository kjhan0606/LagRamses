# First coarse contribution in the analysis grid

Grammar 1777650 read the [z ≈ 48.98 output](../peak_zoom_lepoch_1776336/)
again. Summing individual shells recovered the two independently
accumulated [aperture totals](../peak_zoom_coverage_1776377/). Each
row includes all L8 cells up to the indicated squared distance from
the target cell centre, in grid units.

| Squared radius | Cells | L14 particle centres | Lower-level centres | Lower-level CIC mass fraction |
|---:|---:|---:|---:|---:|
| 0 | 1 | 319,344 | 0 | 0 |
| 1 | 7 | 2,199,324 | 0 | 0 |
| 2 | 19 | 5,822,614 | 0 | 0.00000414 |
| 3 | 27 | 8,210,212 | 0 | 0.00059347 |
| 4 | 33 | 9,890,778 | 0 | 0.00366413 |

The first lower-resolution centres appear at squared radius 5. CIC
assigns mass to the analysis cells from neighbouring particle positions
and therefore gives a different threshold. Use the seven-cell sample
as an inner check and report how statistics change with aperture.
Gravity also depends on matter outside these cells. This selection
does not remove that physical contribution or test native mesh forces.
The [continuous radius](../peak_zoom_clear_radius_1777607/) instead
uses physical distances to particle centres and coarse mesh volumes.
Neither criterion counts members of an evolved galaxy.
