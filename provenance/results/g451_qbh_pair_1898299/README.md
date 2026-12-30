# Restarting QUMOND with two accreting black holes on twice as many MPI ranks

On Grammar, [job 1898299](slurm.psv) restarted a small four-rank QUMOND calculation on both four and eight ranks. The two runs read the same HDF5 file at step 4 and finished at step 8. The original 33 stars kept their IDs. Both runs formed 32 additional stars, carried two black holes with 2,109 sampling particles each, and deposited the same total AGN energy. This test uses enriched gas in a small box with birth level 5 and maximum level 10. The two black holes formed during the control. Their presence says nothing about the formation epoch in G451.

## Why the old reader stopped

The [G451 comparison](../g451_q4_check_1897349/README.md) had tested an early gas snapshot on 16 and 64 ranks. The [stellar comparison](../g451_live_audit_1897478/README.md) had tested QUMOND with stars and no black holes. In the [new control](../g451_qbh_start_1898169/markers.txt), the old reader restored the four-rank file and its AGN ledger on four ranks. With eight ranks it accepted the stellar source identity, then rejected every particle tag except the stellar tag. The sampling particles have a distinct tag. A second condition rejected any black hole history. The [earlier ΛCDM errors](../g451_rank_changes_1896170/README.md) involved the writer count and the signed representation of cloud IDs in a separate conversion.

The [reader](../../../patch/lagRamses/restore_hdf5.f90) now admits this case only through the synchronized G451 QUMOND path. It requires `RAR_HDF5_PRESERVE_HILBERT=0`, `RAR_HDF5_REPARTITION_STELLAR=1` and `RAR_HDF5_REPARTITION_QUMOND_SINK=1` on all ranks. It checks the AGN ledger, the sequence of black hole IDs and each signed cloud index. It sums the mass of the sampling particles for each body before exchanging them. Their masses represent that body once. A history with removed or merged IDs falls outside this test and remains blocked when the serial count exceeds the live count. The [four rejection tests](markers.txt) caught a missing switch, a change from −1 to 4,294,967,295, a larger serial count and a change in one cloud mass. Each stopped before advancing time or creating a dump. All altered inputs were private copies.

## What changed in the measurement

In the [first comparison](earlier/1898217/error.txt), the solver finished both runs. The inventory then failed a check for zero dark matter. Immediately before seeding, the eight-rank log counted 1,599, 1,607, 1,615 and 1,623 entries with zero total dark matter mass. The [source routine](../../../patch/lagRamses/qumond_composite_runtime.f90) had merged the particle lists into the base level. The diagnostic still followed child list heads that could point to stale slots. It also counted thousands of repeat visits on both layouts. The [corrected inventory](../../../patch/cuRamses/diag_eint.f90) reads active and received base grids at the two calls around seeding. The star and cloud counts were unchanged. Both runs then reported zero dark matter, zero duplicate visits and zero broken links at each of the four phases checked per update.

Only the diagnostic object changed between the [reader build](../g451_qbh_build_1898189/) and the [final build](../g451_qbh_counter_1898286/). For each layout, the [audit](comparison.json) compared the output before and after this change. All 244 numerical datasets agreed exactly in each comparison. These included 95 gas arrays, 20 gravity arrays, 82 black hole arrays, 17 particle arrays and 30 AMR arrays. The four-rank restart also reproduced the gas, gravity and black hole fields of the original four-rank reader.

## What changed with MPI size

The [comparison](../../tools/g451_qbh_pair.py) matches AMR grids by position. For each field and level it divides the largest absolute difference by the largest absolute value in the four-rank restart, with a floor of 10⁻³⁰. The last column compares the same restart with the uninterrupted trajectory. It measures the effect of restarting, which can exceed the effect of changing the number of ranks.

| Largest scaled difference | 4 versus 8 ranks on restart | 4 ranks versus continuous |
| --- | ---: | ---: |
| Gas density | 6.11 × 10⁻¹⁷ | 5.07 × 10⁻¹³ |
| All 19 gas fields | 5.23 × 10⁻¹⁵ | 2.09 × 10⁻⁹ |
| Acceleration components | 2.17 × 10⁻¹⁶ | 3.40 × 10⁻¹³ |
| Potential | 2.85 × 10⁻¹⁶ | 2.67 × 10⁻¹³ |
| Black hole mass | 0 | 0 |

Both black holes gained mass. The largest scaled difference in gross or net accretion by body and step was 7.29 × 10⁻¹⁶. Each run recorded 152 AGN deposits with a total requested energy of 8.939208552217104 × 10⁻¹¹ in code units. The measured increase in the gas was 8.939208552217864 × 10⁻¹¹ in both runs. The largest absolute mass drift after accounting for the difference between gross and net accretion was 6.66 × 10⁻¹⁶ in code units. The largest reported field residual was 7.92 × 10⁻¹⁰ or less.

## Scope and records

The [Slurm history](slurm.psv) also records the [first input rejection](earlier/1898154/error.txt) and a [build script failure](earlier/1898268/error.txt). The level-five fixture uses its original refinement policy. Early refinement in the production setup would require a birth level of at least seven for these inputs. The successful build verifies the diagnostic object and both executable markers.

The [baseline](../g451_qbh_start_1898169/), [input checksums](inputs.sha256), [negative controls](copies.json), [runtime settings](doubled/runtime.txt), [outputs](comparison.json) and [cleanup manifest](cleanup.json) identify the test. Verify the compact records with `sha256sum --strict -c grammar.sha256` and `sha256sum --strict -c evidence.sha256`. This four-update test leaves the G451 production queue and executables unchanged. It does not establish long-term agreement, convergence of the AMR field at refinement boundaries, or the speed of a galaxy calculation.
