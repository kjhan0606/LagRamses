# Group 434 gas-origin fields at redshift 99

Grammar job 1805183 used the [registered Group 434 parent cells](../zoom_gas_origins_1803870/g434/) to create an independent binary origin field on levels 8 through 12. A value of one selects the descendants of the 2,196 coarse cells in the trace. The extra cells in the refinement buffer have a value of zero. The two cosmologies mark the same 8,994,816 cells on the finest initial mesh. The reader checked that all marked cells lie in the native refinement mask and verified the count and integrated gas mass independently for every parent ID.

| Model | Gas mass inside trace / homogeneous box baryon mass | Largest relative difference from registered per-parent mass |
| --- | ---: | ---: |
| ΛCDM | 0.000132658098310972 | 2.22e-16 |
| Baryon-only QUMOND | 0.00013084194722586047 | 0 at recorded precision |

The ten full fields are under /gpfs/kjhan/RAR_QUMOND/initial_conditions/g434_gas_origin_1805183/{l,q}/ic{8..12}/ic_origin. Their logical size totals 1,418,800,816 bytes. The files use model-specific GRAFIC headers. The field checksums are relative to that directory. The input checksums identify the archived registration catalogue and summary. The small results and producing code are stored here alongside the [corresponding G451 measurements](../g451_gas_origin_1804567/).

These are independent initial labels, staged outside the scheduled runs. The production birth mask includes the buffer and controls star formation. Following the new label requires a separate passive scalar evolved through mesh changes, restart, stellar birth and mass return. These files do not establish a descendant or a galaxy correspondence.
