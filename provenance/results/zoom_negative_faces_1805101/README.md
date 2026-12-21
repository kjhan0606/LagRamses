# Location of the first negative gas internal energies in the dense QUMOND test

Grammar job 1805101 read both ranks of the [step-25 test](../zoom_gas_predictor_1805016/1805007/). The last mesh publication and the first gravity kick of update 26 agree on the source density and acceleration of every finest-level leaf. The periodic leaves cover the unit box. All 64 level-six leaves have one matching first-kick record. We recovered the internal energy density immediately before the kick from the receiving density, momentum and total energy. For each face we determined the level and owner of the neighbouring leaf.

| Faces adjacent to coarser leaves | Level-six cells | Negative before the kick |
| ---: | ---: | ---: |
| 0 | 8 | 0 |
| 1 | 24 | 0 |
| 2 | 24 | 0 |
| 3 | 8 | 4 |

Four of the eight corners of the refined region had negative internal energy. Two of the four shared a face with another MPI rank and two had all face neighbours on the same rank. All four had both the x and y coarse neighbours on the same signed sides (both positive or both negative). Both z orientations occurred in each pair. These counts locate the failure for one mesh and one time step. They do not identify the flux responsible or measure a failure rate for the galaxy zooms.
