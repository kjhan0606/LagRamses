# QUMOND step 480 and the rejected net gas momentum

Grammar job 1895771 used the [reordered G451 gas checkpoint](../g451_scale_check_1895780/) at redshift 58.832. The [MPI step](accounting.psv) finished normally. The following [comparison](comparison.json) rejected 10 of 124 values in steps 480–483. Every rejection was a Cartesian component of the net gas momentum. The largest difference was 7.65 × 10⁻¹⁹ in code units. The largest relative difference was 1.25 × 10⁻⁶. The original test used a relative tolerance of 10⁻⁷ and an absolute tolerance of 10⁻²⁵. The batch job remains failed.

## Checkpoint and evolution

Job 1898581 [matched the input octs](cells.json) by level and coordinates. Both layouts had 48,499,508 leaf cells. The relative L₂ differences in gas velocity and acceleration were both zero, including in the tracer selection. The sum of absolute contributions to each momentum component exceeded the absolute value of the net sum by factors of [1.57 to 6.59 × 10⁷](conditioning.json). The net sum therefore amplifies small changes in how the contributions are added.

We also compared [two sums of the same gas](inventory.json) in each run before sink creation. The [first](../../../patch/cuRamses/diag_eint.f90) traverses the active octs and their leaf cells. The [second](../../../patch/lagRamses/qumond_composite_sinks.f90) sums the composite mesh. In the [interval between the two calls](../../../patch/lagRamses/qumond_composite_runtime.f90), the code prepares the particle lists. The gas inventories bracketing the second sum agree exactly in the printed data. There were no particles or sinks.

| Comparison over four steps | Momentum components outside tolerance out of 12 | Largest relative difference | Largest absolute difference in code units |
| --- | ---: | ---: | ---: |
| Two sums within the 16-rank run | 8 | 2.45 × 10⁻⁶ | 1.06 × 10⁻¹⁸ |
| Two sums within the 64-rank run | 5 | 4.92 × 10⁻⁷ | 1.75 × 10⁻¹⁹ |
| Original comparison between runs after the birth routine | 10 | 1.25 × 10⁻⁶ | 7.65 × 10⁻¹⁹ |

The first diagnostic attempt (1898572) assumed exact equality between different phases of an update. The measured fractional differences across those phases reach 4.67 × 10⁻⁹. The [revised analysis](../../tools/g451_q480.py) records that drift separately, uses the original tolerance across phases and requires exact agreement between the two bracketing inventories.

The same-state comparison shows that summation alone can exceed the test tolerance. Over the four updates, the differences in total mass, total energy and rms acceleration amplitude stayed below 3 × 10⁻¹⁴ in relative terms. The solvers each took 336 iterations. Neither branch saved the mesh at step 484, so the logs cannot establish cell-by-cell agreement after evolution. The [native restart at step 621](../g451_q4_check_1897349/) provides a separate four-update check with final cell data.

The last three updates averaged 435.33 s on 16 ranks and 133.45 s on 64 ranks. This timing describes the reordered test. Its 4.26 GiB rank peak informed the [next memory request](../g451_z24_1898579/). The planned integration uses the native reader and the original HDF5 file.
