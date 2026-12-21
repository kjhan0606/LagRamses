# How much of the initial gas tag belongs to the selected parent cells?

At redshift 99 we sum the gas mass in all level-12 descendants of the traced level-8 cells. The region definitions use the [collisionless parent selection](../target_overlap_1801612/). We divide this mass by the integral over the entire padded gas tag. Each model uses its own initial density field and box mass. The input density floor modifies zero marked cells in the eight inventories. The compact control uses the identical G451 density files, as verified through the native input links. See the [full-precision fractions](fractions.csv).

| Region and mask | Traced fraction of tagged volume | Traced fraction of tagged gas, ΛCDM | Traced fraction of tagged gas, QUMOND |
| --- | ---: | ---: | ---: |
| G434 | 15.58% | 15.71% | 15.58% |
| G451 | 26.71% | 27.07% | 26.71% |
| G451 compact control | 81.49% | 82.00% | 81.49% |
| G470 | 27.20% | 27.62% | 27.20% |

In G451 the trace mass is identical across the two mask choices within each cosmology. Changing the buffer alone increases the fraction by about 55 percentage points. The scheduled G451 evolution uses the original mask. Agreement of the tracer integral with the native hydro inventory checks the reader. It cannot identify which late objects descend from which part of the marked region. These initial fractions do not measure the fraction of foreign gas in any eventual galaxy.

In two separate star-formation controls we also recorded the [particle fields](stellar_schema.json). Both store stellar position, velocity, mass, formation epoch and an identity. Neither particle table has a dedicated parent Lagrangian cell identifier. The controls contain 69 and 126 active stars. They use separate setups and do not enter the cosmological galaxy sample. Evidence for a cross-model counterpart must come from independent descent or association information in addition to a shared zoom tag. A split or an absent counterpart remains a possible outcome.

Job 1803854 stopped at the older G451 inventory format. Grammar job 1803860 used the [separate verified mass inventory](../zoom_first_mass_1801836/) for that run, checked the shared density files in each case, and completed.
