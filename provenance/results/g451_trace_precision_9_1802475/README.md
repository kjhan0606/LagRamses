# Does single precision preserve perturbations within the G451 trace?

We compared the [two-level G451 fields](../zoom_ic_precision_1802438/) cell by cell at redshift 99. All 2,015 parent cells from the halo trace have eight marked children on this mesh (16,120 cells in total). We subtract each parent-cell mean from the child values and compare the signed perturbations at identical positions. Each child contributes equal volume. The relative error is the rms of the cellwise difference divided by the rms of the double-precision fluctuations. For velocities we sum over the three Cartesian components before taking the square root. For the CDM-minus-baryon velocity we first subtract the species velocities in each precision.

| Quantity | Double-precision rms | Rms difference | Relative error (%) |
| --- | ---: | ---: | ---: |
| ΛCDM baryon density contrast | 0.04007 | 3.22e-8 | 0.0000804 |
| Baryon-only QUMOND density contrast | 1.092e-6 | 2.25e-11 | 0.00206 |
| ΛCDM baryon velocity (km/s) | 1.112 | 0.0001974 | 0.0178 |
| Baryon-only QUMOND velocity (km/s) | 0.0007650 | 0.000001521 | 0.199 |
| ΛCDM CDM-minus-baryon velocity (km/s) | 0.04756 | 0.0002698 | 0.567 |

The relative L2 errors in the generated white noise are 3.56e-8 and 2.96e-7 at levels 8 and 9. Each QUMOND writer read the same noise files as its ΛCDM counterpart. Both precisions resolve a finite small-scale baryon signal in the baryon-only run. The differential CDM velocity is more sensitive to precision than the baryon velocity alone. The quoted changes apply to the eight-child comparison and do not establish accuracy at level 12. Grammar job 1802475 used existing initial fields only.
