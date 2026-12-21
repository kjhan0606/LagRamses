# How much of the z ≃ 9 gas can the expanded zoom supply?

The common initial volume was chosen using 41 ΛCDM particle origins plus a 33-cell initial aperture. The [union contains 50 parent cells](peak_tier_source_2026-12-21.md). The ellipsoidal MUSIC mask places all 50 on L14. Gas can arrive from a much larger region, particularly under QUMOND. We compare the initial gas mass available at each resolution with the measured gas mass in the coarse parent. This addresses the choice of zoom before long hydrodynamic evolution.

## Same position and epoch

[Grammar 1800992](results/origin_budget_1800992/capacity.csv) uses the [integrated initial masses](results/peak_ellipsoid_fields_1800634/summary.json) on disjoint leaves and the [matched parent catalogue](results/peak_z9_peaks_1798823/). Both branches measure a sphere around the periodic parent cell (15, 226, 88) at scale factor 0.100030916. Radii 2 and 4 in L8 intervals contain 33 and 257 cell centres, respectively. Within each branch the unit is the mean baryon mass of one L8 parent cell. The catalogue normalizes each gas field by its own mean. We independently reproduced the earlier QUMOND supply calculation at both radii. The site is the second selected QUMOND peak. It is not identified with a ΛCDM galaxy.

| Model | Radius in L8 intervals | Gas in parent aperture | Gas initially on L14 | Maximum supplied by L14 | Maximum supplied by L12–14 |
|---|---:|---:|---:|---:|---:|
| QUMOND | 2 | 3157.82 | 188.29 | 5.96% | 6.32% |
| QUMOND | 4 | 7060.41 | 188.29 | 2.67% | 2.83% |
| ΛCDM | 2 | 39.76 | 189.51 | 100% | 100% |
| ΛCDM | 4 | 264.23 | 189.51 | 71.72% | 76.07% |

The upper fraction is the smaller of unity and initial mass divided by parent aperture mass. A value of 100% only means enough mass exists somewhere in that part of the initial grid. The bounds apply to the prescribed initial hierarchy **if the zoom requires the parent aperture mass**. The zoom can change the collapse history. Later adaptive refinement can resolve incoming gas at finer spatial resolution while it carries fluctuations seeded at coarser initial resolution. The calculation counts the generated MUSIC cells before RAMSES padding. In the ΛCDM first-step log the 49,293,632 supplied L14 sites acquire 2,310,336 additional buffered sites. Neither count measures the number of bound particles in an eventual galaxy.

The 50 common source cells alone have 50.07 QUMOND parent-cell masses, enough for at most 1.59% of the radius-two QUMOND aperture. Even sending all the initial L12–L14 gas to the site would leave at least 93.68% of that aperture mass to start on L11 or coarser. This lower bound is conditional on the measured parent mass. The 100% budget in the corresponding ΛCDM aperture leaves its actual gas origins undetermined.

## Implications for the paired zoom

At mean initial density, assigning 90% of the parent QUMOND radius-two gas mass to one resolution requires mass equivalent to 11.64 million L12 elements, 93.13 million L13 elements or 745.02 million L14 elements. These are conversions of aperture mass into nominal initial mass elements. They do not determine a containing shape, a computational allocation or a final particle count. They exclude the enclosing space between separate streams, buffer layers and any demand for a larger final aperture. [Element counts](results/origin_budget_1800992/mass_elements.csv).

Use the expanded L14 calculations to compare forces and sensitivities at fixed initial positions. An inference about the resolved origin of a forming galaxy also needs the supply region of the QUMOND gas. The tag in the two parents identifies a 7,153-cell sphere at z = 99. Every L12–L14 initial cell lies inside this sphere. At fixed final aperture mass, the initial high-resolution supply must satisfy two limits: available mass in the initial mask and the fraction actually arriving from the tagged sphere. For each level cutoff, let Sᵢ and Sₒ be the supplied masses inside and outside the sphere and let T and U be the tagged and untagged aperture masses. The combined ceiling is [min(Sᵢ,T) + min(Sₒ,U)]/(T+U). This uses coarse-parent tracer transport as a forecast for a zoom with the same large-scale flow. Numerical diffusion and the unknown origins within each tagged portion limit the interpretation.

[Grammar 1800993](results/origin_budget_1800993/capacity.csv) verified the two parent aperture masses against the untagged catalogue after the [final overlap measurement](peak_origin9_2026-12-21.md). For the existing mask the transported scalar leaves the QUMOND L14 ceilings at 5.96% and 2.67%. In ΛCDM, nearly all aperture gas at both radii comes from the original radius-12 sphere; the L14 mass budget still caps the radius-four contribution at 71.72%. These bounds do not give the actual amount of L14 gas that reaches either aperture.

[The completed QUMOND tracer run](peak_origin9_2026-12-21.md) shows that the centred initial sphere of radius 12 supplies 70.54% of the radius-two aperture and 49.20% of the radius-four aperture. For L14 the total available mass imposes the tighter ceiling. For an enlarged finest region restricted to that sphere, the tracer fractions impose an additional limit even if the entire sphere could be resolved at the finest level.

The [exterior gas current measurement](peak_exterior_directions_2026-12-21.md) motivates a −z initial label. This targets one possible extension of the original volume without changing the hydrodynamic zoom mask.
