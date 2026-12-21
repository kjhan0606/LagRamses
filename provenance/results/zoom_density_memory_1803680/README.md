# Spatial evolution of the gas density difference

We measured the difference between the ΛCDM and QUMOND gas densities in the same 33 comoving parent cells of the 100 Mpc/h control volume. We defined each density relative to the cosmic mean gas density of its own model. We subtracted the regional mean of the difference separately at each epoch. Let x be the centred difference at z=99 and y the centred difference at the later epoch. We fit y=b x+r by equal-volume least squares. The amplitude b describes the component parallel to the initial difference. The ratio of mean squared residual r to mean squared y measures the part of the later pattern that cannot be reproduced by an offset and an overall scaling of the initial pattern.

| Redshift | Initial rms | Later rms | Fitted amplitude | Residual rms | Residual variance as a fraction of later variance |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 98.246 | 0.04017 | 0.04056 | 1.00971 | 0.00008363 | 0.000004251 |
| 84.471 | 0.04017 | 0.04878 | 1.21275 | 0.002594 | 0.002828 |

At z=84.471 an offset and a 21.3% amplification of the original pattern describe 99.72% of the spatial variance of the difference. The uncentred regional mean difference rises from 0.020406 to 0.026004. The projection describes spatial similarity in the same cells used for the fit. It cannot assign this fraction to an initial-condition cause, separate the gravity law, or test a galaxy rotation curve. Each cell spans 0.390625 comoving Mpc/h. The 33-cell selection and epochs are the original [first](../zoom_trace_growth_control_1802154/) and [second](../zoom_trace_growth_control_z84_1802202/) measurements, not six zoom targets or an independent sample.

Grammar job 1803680 used two small archived cell tables. Both parent manifests, the cell counts, and each model's mean density were checked. We verified the finite-volume variance identities for the change y−x and for the fitted residual. No snapshots were produced. Job 1803681 applies the measurement at the second common epoch of G434 after the two resumed checkpoints and the first growth measurement. Jobs 1803682–1803684 apply it at the first common epoch of G1059, G487, and G503. Each reads existing checkpoints and produces only a cell table, summary statistics, and provenance. For the two compact zooms the mask digest refers to the staged compact mask.
