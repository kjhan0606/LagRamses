# Mass resolution of the G451 progenitor

Grammar job 1914351 linked Group 451 to earlier outputs of the
25 Mpc/h collisionless parent. The analysis selects the HOP group
with the largest overlap with the final spherical halo. At each
epoch we count particles within the progenitor's R200c. The
175-particle inner cohort uses the intersection of the five
final aperture selections from
[the original halo trace](../zoom_inner_origins_1804608/).

| Redshift | Halo mass (solar masses) | Traced parent particles within R200c | Final inner cohort inside R200c | L12 CDM mass equivalents | L13 CDM mass equivalents |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 4 | 4.99 × 10¹⁰ | 413 | 129 of 175 | 1,691,648 | 13,533,184 |
| 1 | 1.26 × 10¹¹ | 1,039 | 166 of 175 | 4,255,744 | 34,045,952 |
| 0 | 1.62 × 10¹¹ | 1,341 | 175 of 175 | 5,492,736 | 43,941,888 |

The parent samples mass at level 8. We multiply each traced count
by 8 to the power of the difference in refinement levels to
express the traced CDM mass in units of the corresponding finest
particle mass. The factor is 4,096 for L12 and 32,768 for L13.
Both estimates exceed one million at redshift 4. The actual
enclosed CDM count and the stellar and gas distributions still
require the evolved hydrodynamic outputs.

The [values and source digests](resolution.json) come from the
verified parent analysis under
/gpfs/kjhan/RAR_QUMOND/analysis/g451_parent_assembly_1914351.
Its redshift-4 output provides a comparison epoch for the paired
hydrodynamic continuation when earlier outputs have yet to resolve
a rotating galaxy.
