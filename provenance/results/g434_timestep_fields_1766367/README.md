# Matched QUMOND and Newtonian baryon-only fields at z=85.87

Grammar job 1766367 compares the verified native snapshots from Jobs [1765622](../qumond_g434_adaptive_1765622/README.md) and [1766352](../g434_newton_restart_1766352/README.md). The code checks exact oct coordinates and child flags, matched scale factor and force modes. The comparison reads the 72,006,460 leaves in both snapshots, using volume weights and no spatial interpolation. All four fields are in the same code-unit convention. The JSON expresses Newtonian over QUMOND rms ratios and relative rms differences using QUMOND as the denominator.

| Region | Leaves | QUMOND/Newtonian density contrast rms | Velocity rms | Acceleration rms | QUMOND/Newtonian specific thermal energy rms |
| --- | ---: | ---: | ---: | ---: | ---: |
| Outside original zoom mask | 17,103,910 | 1.468 | 8.113 | 44.315 | 1.00000019 |
| Inside original zoom mask | 54,902,550 | 1.772 | 13.847 | 84.273 | 0.99978818 |

Both arms share a baryon-only initial realization and a prescribed expansion history. These ratios measure gravitational response in the early neutral gas and not a rotation curve or a ΛCDM comparison. The acceleration enhancement exceeds the density-contrast enhancement at the measured epoch. The specific internal energy remains close in amplitude; its spatial difference and time-step convergence at this epoch require further analysis. The original ΛCDM mask remains a registered comparison region, not a QUMOND-selected galaxy. The analysis stores compact tables and checksums, without a new simulation snapshot.
