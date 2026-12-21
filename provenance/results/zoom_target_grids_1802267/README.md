# Zoom initial-condition geometry for the three remaining targets

The 25 comoving Mpc/h parent has six [disjoint traced regions](../target_overlap_1801612/). Job 1802267 used the native lagMUSIC hierarchy constructor from the [paired-deck calculation](../zoom_target_grids_1801667/). For G1059 and G487 we enclosed the full periodic trace in an axis-aligned box. The supplied box must enclose all corners of the traced parent cells with four level-12 cells of padding at each face. The other four targets reproduce their existing hierarchies. Both cosmologies have identical Poisson and convolution geometries for each target. This job stopped before random-number generation. Actual refinement coverage in both sets of written fields still requires verification.

| Group | Finest convolution, old to new | Finest Poisson grid now | Estimated stored fields and noise, GiB | Estimated IC peak RSS, GiB |
| --- | --- | --- | ---: | ---: |
| 451 (calibration) | 536³ | 528 × 366 × 438 | 19.0 | 31.0 measured |
| 470 (cross-check) | 780³ | 436 × 772 × 288 | 42.3 | 95.5 |
| 1059 | 1620³ to 1140³ | 220 × 348 × 1132 | 111.2 | 298 |
| 487 | 1828³ to 1604³ | 892 × 1596 × 396 | 330.5 | 830 |
| 503 | 1572³ | 1212 × 1564 × 716 | 375.3 | 782 |

For storage we count 12 LCDM and six baryon-only GRAFIC files per level. Each file has 56 header bytes plus nz records of 4 nx ny + 8 bytes. Each shared white-noise file has 12 header bytes plus eight bytes per convolution cell on level 8 and 64 bytes per convolution cell on levels 9 through 12. We verified the file lengths at every level against G451. The estimates exclude logs, temporary files, and subsequent simulation outputs.

The largest MUSIC step in G451 (1801685.0) used 32,491,356 KiB. We scale its RSS by the finest convolution volume. The running G470.0 step (1801818.0) registered 96,758,136 KiB at inspection. The calibration does not bound later workspace allocation or establish a particle count inside an evolved halo. The measured node memory is about 504 GiB. We select G1059 for the next paired IC job. The one-rank projections for G487 and G503 exceed one node, and require a different execution strategy.
