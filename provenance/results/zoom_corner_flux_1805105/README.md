# Gas transport at all eight corners of the refined region

Grammar job 1805105 read the six signed fluxes from the [verified replay](../zoom_dense_flux_1805095/) of update 26. The 64 finest cells occupy a four-cell cube on each axis. Each corner has three neighbours within the cube and three coarser neighbours outside. We compared all eight corners at the same time on the same mesh. The cell classification uses the sign of the internal energy before the first gravity half-kick and after gas transport. The initial state is the gas state immediately before the first directional flux update.

| Mean in units of 1e-8 of code energy density | Four corners ending negative | Four corners ending positive |
| --- | ---: | ---: |
| Initial internal energy density | 3.312 | 42.634 |
| Three coarse-facing flux contributions combined | 1.069 | −0.231 |
| Interior x face | −3.769 | 4.251 |
| Interior y face | −1.517 | −0.906 |
| Interior z face | −1.542 | −0.894 |
| Quadratic velocity correction | −0.020 | −0.002 |
| Final internal energy density | −2.467 | 44.852 |

Each signed flux contributes the energy increment minus initial velocity dotted with the momentum increment plus one half the initial squared speed times the density increment. The additional term is minus one half the final density times the squared change in velocity. We checked this identity against the independently recorded final state for every corner. The individual terms and coordinates are in corners.csv.

The corners that became negative began with about one thirteenth the mean thermal energy density of the other corners. The interior x face depleted the thermal energy at each failing corner and supplied energy at each surviving corner. The initial thermal contrast therefore predates this update. Its origin cannot be inferred from this flux record. The test used synthetic dense gas and measures no galaxy property.
