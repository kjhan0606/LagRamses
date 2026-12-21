# Where exterior-labelled gas approaches the QUMOND peak

The initial sphere of radius 12 parent cells [contributes 70.54% of the gas inside the radius-two aperture at z ≃ 9](peak_origin9_2026-12-21.md). The binary tracer labels the whole sphere and carries no information about which initial direction supplied the exterior complement. The final checkpoint does store momentum and the tagged density. We used them to ask where that complement is moving inward at the endpoint. This question has a different time reference from the direction of origin.

## Endpoint currents

[Grammar 1801020](results/tag_arrival_1801020/sectors.csv) used the verified 256³ snapshot from 1798055. Around parent cell (15,226,88) we enumerated each face with one cell centre inside a sphere and its neighbour outside. We assigned each face to a cone by the largest absolute component of its midpoint displacement. Ties share weight equally. The six cones have cubic symmetry and do not describe disc coordinates. We used the exterior density ρ − ρtag without clipping. Both densities are nonnegative in the selected cube. We recovered the previously published aperture masses and fractions at radii 2, 4 and 12.

One flux estimate averages the normal label current on the two sides of a face. The second averages the two normal gas velocities and uses the upstream label density. We added positive inward currents separately from outward currents. Rates in the CSV use code density times code velocity with a common unit face area. The reported shares sum to one across the six cones. The calculation uses cell-centred states from one output. The actual time-integrated Riemann flux is unavailable. As a frame sensitivity check, we subtracted the mass-weighted gas velocity inside each aperture and repeated the calculation on the same faces. Synthetic radial inflow gives equal shares in six sectors; translation gives zero net flux in the fixed frame and vanishing currents in the translating frame.

| Aperture radius in parent cells | −z share, fixed comoving aperture | −z share, aperture moving with gas |
|---|---:|---:|
| 2 | 37.6–44.1% | 22.4% |
| 4 | 42.0–49.3% | 31.2–36.7% |
| 8 | 33.7–36.6% | 24.9–27.4% |
| 12 | 29.1–29.6% | 20.8–21.4% |

The ranges span the two estimators. All 16 combinations place −z first. Its lead can be small. For the upwind estimate in the moving frame the two leading shares are 22.39% and 22.03% at radius two, and 20.79% and 20.37% at radius twelve. These comparisons share one realization and one epoch. They provide neither independent detections nor the cumulative mass crossing these surfaces.

## Initial direction test

We chose the initial −z sector as a follow-up to the endpoint ranking. The measured quantity will be the fraction of the final aperture gas tagged initially in that sector outside radius 12. Comparing it with the earlier complement fraction estimates the share of exterior-origin gas initially in −z. This combines two separate passive-scalar runs and requires checks of scalar conservation, out-of-bounds mass and agreement of the evolved bulk gas fields. A single directional label will not reconstruct all six source fractions.

The [initial mask generator](tools/peak_initial_sector.py) uses the shortest periodic displacement about the fixed initial centre, excludes the 7,153 cells inside radius 12, and splits ties across axes. At a half-box separation it splits the two equally short signs on that axis. In each input plane it checks that six labels sum to the exterior indicator to float32 precision. It validates the symmetry of their volumes, measures their initial gas masses, reproduces the earlier sphere mass, and round-trips the selected field through the GRAFIC file with an explicit orientation check. The tagged field is passive slot 18 (ic_pvar_00013). This executable has 18 hydro variables and reserves slots 7–17 for enrichment. It cannot carry six independent directional scalars simultaneously in its verified layout. Packing sector IDs into one scalar would give only a mixture average after advection.
