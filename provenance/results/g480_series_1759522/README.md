# Group 480 L11 force series through the first load redistribution

Grammar 1759522 completed in 17 min 24 s using 5b33f1f0 and [build 1759506](../g480_build_1759506/README.md). All 13 pre-kick force collections covered 1,500,160 tagged sites once each. The first sample agreed with [the initial force reference](../g480_force_1759063/README.md). All 12 coarse censuses and logged grid and energy histories matched [the previous control](../g480_evolve_1758757/README.md). No snapshots or backups were produced. The 13 binary tables, executable and run log remain in /gpfs/kjhan/RAR_QUMOND/runs/g480_series_1759522. The [hashes](series.sha256) identify the tables in time order.

The [epoch measurements](epochs.csv) use accelerations on L10 blocks with the initial membership labels. At each epoch fit a single amplitude multiplying the initial field after subtracting the regional mean. The vector residual is the norm of the difference from the fitted field divided by the current norm. Fit the symmetric trace-free part of the gradient separately. All accelerations are in code units.

| Selection at a = 0.02704831 | Vector gain | Vector residual | Shear residual | Lattice torque rotation |
|---|---:|---:|---:|---:|
| Virial intersection | 1.83991 | 1.587% | 5.707% | 1.222° |
| Inner union | 1.86471 | 2.536% | 6.669% | 0.372° |

These changes include physical growth and numerical effects over the integration. They measure departures from uniform rescaling within one realization. The angular changes use the original lattice and block averages. In particular the [initial compression bound](../g480_torque_1759477/README.md) for the inner union alone exceeds its measured angular change. Neither a physical spin rotation nor convergence of the evolved galaxy follows. The [threshold control](../g480_impact_1759796/README.md) uses the same initial conditions.
