# Thermal contrast before the dense gas transport failure

Grammar job 1805118 reconstructed the internal energy density at eight fixed comoving positions in run 1805007. Each position is at the centre of one of the [eight final corners](../zoom_corner_flux_1805105/). The first update samples the enclosing level-five leaves. Each later update samples a level-six leaf. For every position and update we matched the source density and three force components to the contemporaneous kick record. Positions follow the mesh and do not track individual fluid elements.

The table gives mean internal energy densities immediately after transport and before the first gravity half-kick, in units of 1e-8 of the code energy density. The final sign defines the two groups of four only for this retrospective comparison.

| Update | Refinement level | Four ending negative | Four ending positive | Positive group's mean / other mean |
| ---: | ---: | ---: | ---: | ---: |
| 1 | 5 | 1079.37 | 1080.12 | 1.0007 |
| 2 | 6 | 534.66 | 535.61 | 1.0018 |
| 13 | 6 | 60.53 | 67.45 | 1.115 |
| 21 | 6 | 22.65 | 47.51 | 2.098 |
| 24 | 6 | 8.62 | 45.47 | 5.274 |
| 25 | 6 | 3.31 | 45.10 | 13.61 |
| 26 | 6 | −2.47 | 44.85 | |

The ratio first exceeded 1.1 at update 13, two at update 21, and five at update 24. The groups had almost equal mean thermal energies on either side of the refinement change. The large contrast developed over the following updates on the fine mesh. This history alone cannot separate fluxes or source terms in the earlier updates. The update-25 value above is measured immediately after transport. The separately archived start of update 26 has group means of 3.31 and 42.63 in the same units.

The table of individual positions includes the endpoint kick for all 25 successful updates. The failed update stopped before the endpoint kick.
