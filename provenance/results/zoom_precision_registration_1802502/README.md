# G451 initial phases on the original parent grid

Grammar job 1802502 compared the single- and double-precision level-8 noise from [G451](../zoom_ic_precision_1802438/) with the archived G434 parent realization. We applied the recorded periodic translations before comparing all 256³ samples. Double precision gave exact agreement. In single precision the relative rms difference was 3.56 × 10⁻⁸ and the largest absolute difference was 2.76 × 10⁻⁷. Moving the zoom field by one extra parent cell raised the relative rms difference to 1.414 in both precisions. The test covers the common large-scale realization. Fine-scale velocities, peak memory during generation, and late-time galaxy matches require separate measurements.

## Disk requirements for the remaining targets

The [five-level mesh dimensions](../zoom_target_grids_1802267/) give the sizes below for a pair of redshift-99 initial conditions. The two models write 18 single-precision GRAFIC fields in total. Each file occupies 56 + nz (8 + 4 nx ny) bytes. Both models share one noise cache per level. Each single-precision cache occupies 12 + 4 N bytes, where N is the convolution grid volume at level 8 and eight times the convolution volume on finer levels. Temporary files and later evolution outputs are outside the estimate.

| Target | Model fields (GiB) | Shared noise (GiB) | Total (GiB) |
| --- | ---: | ---: | ---: |
| G487 | 45.45 | 142.52 | 187.97 |
| G503 | 106.91 | 134.20 | 241.11 |
