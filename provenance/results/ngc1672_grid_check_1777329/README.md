# NGC 1672 outer acceleration contrast on five grids

Grammar 1777329 reconstructed each contrast from the three radial
accelerations in the 675 rows. Grammar 1777303, 1777304 and 1777305
used the PHANGS, H I and infrared disc orientations. The 384 grid
reproduced the [previous calculation](../ngc1672_outer_summary_1775523/).
We used the same five gas maps and nine halo choices at every setting.
A case with added molecular mass is a sensitivity experiment.

For each gravity law C is the base-ten log acceleration at 152 arcsec
minus the value interpolated in log radius between 120 and 184 arcsec.
The gap is C for QUMOND minus C for baryons plus NFW. Across the five
grids the 675 gaps range from 0.001688 to 0.017138 dex. At 250 pc the
smallest paired gap is 0.002217 dex. The same baryons and orientation
enter each pair. Reusing a galaxy with changed assumptions does not
supply independent detections.

## Largest absolute changes in the gap in units of 0.001 dex

| Orientation | 500 to 375 pc | 375 to 250 pc | Larger box at 500 pc | Larger box at 375 pc |
|---|---:|---:|---:|---:|
| PHANGS | 1.043 | 1.026 | 0.076 | 0.094 |
| H I | 0.063 | 0.146 | 0.078 | 0.094 |
| Infrared | 0.545 | 0.267 | 0.067 | 0.082 |

The first two comparisons use a 192 kpc periodic box. The other two
increase its length to 256 and 288 kpc respectively. At PHANGS orientation
the last two refinement increments have similar maxima. At H I orientation
the latter maximum increases. The results support a persistent sign over
the tested settings but give no general continuum error bound. The
max_abs_change vectors in summary.json order the entries as baryons,
QUMOND, baryons plus NFW and the paired gap.

These calculations use photometry and integrated emission maps only.
See the [prior exposure disclosure](../../NGC1672_KINEMATIC_EXPOSURE_2026-12-18.md)
before using this galaxy in any predictive comparison.
