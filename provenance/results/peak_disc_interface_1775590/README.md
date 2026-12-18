# Same-cell comparison across the final AMR boundary

Grammar 1775590 compares [the restricted disc](../peak_disc_edge_1775586/)
with a diagnostic assembled from two independent wide solutions.
At level L, inside the boundary use the L solution. Outside, use the
L−1 solution at the same cell centres as the restricted mesh.
The joined values are an interpolation control, not a potential
solving a single field equation.

The resolution column gives the change from the wide L prediction
to this control. The interface column compares the restricted mesh
with the control. It includes the global response of both Poisson
solves to the changed discretization. It cannot uniquely identify
a local stencil error. The script checks the total against the parent
table. Peak speed fractions use the three pilot rings. Face fractions
compare native cells immediately adjacent to the interface at |y| < 1.6
kpc with the matching wide cells, without horizontal interpolation.
Input manifests refer to the corresponding Grammar directories.

| QUMOND level | Resolution (dex) | Interface (dex) | Peak fine face | Peak coarse face |
|---|---:|---:|---:|---:|
| 20 | 0.000731 | 0.001005 | 0.882% | 0.927% |
| 21 | 0.000188 | 0.000098 | 0.535% | 0.373% |

At L21 the shift in the mean contrast is small even though individual
cells on the fine side differ by up to 0.535 per cent in equivalent
speed. Tests on structured discs should report local changes and
the ring statistic together.
