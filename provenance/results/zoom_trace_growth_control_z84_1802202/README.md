# Gas mass in the common zoom region at redshift 84.471

We compared two hydrodynamic checkpoints at scale factor 0.0116998777905789. The 33 fixed parent cells have the same coordinates as in the [earlier measurement at redshift 98.246](../zoom_trace_growth_control_1802154/). Each cell spans 0.390625 comoving Mpc/h. The sum of the AMR leaf volumes covers each parent cell exactly. The initial gas densities agree cell by cell with the earlier measurement.

| Model | Initial gas density / cosmic mean | Final gas density / cosmic mean | Gas mass change from z = 99 | Gas mass change from z = 98.246 | Cells gaining gas since z = 98.246 |
| --- | ---: | ---: | ---: | ---: | ---: |
| ΛCDM | 1.020932 | 1.026742 | +0.5691% | +0.5450% | 22 of 33 |
| Baryon-only QUMOND | 1.000526 | 1.000738 | +0.02121% | +0.02080% | 33 of 33 |

Both regions gained mass. The larger increase in ΛCDM occurred despite a decrease in eleven of the 33 cells. The two cosmologies start with different density and velocity perturbations. The comparison describes gas at fixed comoving coordinates before a resolved galaxy forms. It does not isolate a gravity law or give a rotation curve.

Grammar job 1802202 read the existing QUMOND and ΛCDM checkpoints from jobs 1793478 and 1793479. The snapshot manifests identify the two HDF5 files. The run wrote cell densities and a summary without generating a new snapshot.
