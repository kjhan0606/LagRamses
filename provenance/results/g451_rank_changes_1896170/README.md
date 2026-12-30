# Changing the MPI rank count for G451

The [continuation script](../../tools/g451_resume.sbatch) uses the original eight ΛCDM and sixteen QUMOND ranks to restore the saved Hilbert domains. This choice carried the first gas tests into the matched restarts. We have yet to measure which allocations give the shortest time for a fixed physical interval. The [four-step baseline](../g451_scale_check_1895780/README.md) at the third common output gives 204.84 s per coarse update for ΛCDM and 435.33 s for QUMOND after excluding startup. The two models have different time steps. The measurements cover the early gas phase only.

## Two restart failures

Job [1895769](1895769/stopped.log) stopped during initialization of the 32-rank ΛCDM zoom. The smaller [1896231](1896231/stopped.log) reproduced the error. The ΛCDM build includes the MPI count in the suffix of its stellar data. The [repartitioner](../../tools/g451_repack.py) now checks the digest of the 5,459,848 stellar table entries and validates the full suffix against the build. It updates only the recorded rank count at zero-based index 5,459,850. Undoing that change must recover the entire source record byte for byte. The two builds use different suffixes.

After that repair, [1896261](1896261/stopped.log) failed to find the central particle of the one black hole in the stellar test. Keeping base octs together and copying the saved Poisson validity flag left [the same error](1896339/stopped.log). The [instrumented run](1896381/doubled.txt) found the missing identifier on entry to the tree update. Only that run used the instrumented executable.

The [particle audit](../g451_id_words_1896430/words.json) traced the problem to the conversion of signed particle IDs. The HDF5 integer type stores eight bytes with 32 precision bits. Ordinary numeric reads reported zero differences. Reading the full storage with the file datatype showed that all 2,109 cloud particles had changed from −1 to 4,294,967,295 in both earlier 16-rank copies. Job [1896426](../g451_repack_1896426/layout.json) preserved all eight bytes and recovered every ID. The [32-rank G451 copy](../g451_repack_1896246/layout.json) contains only positive dark matter IDs. All 51,043,042 full IDs already agreed with the original after reordering.

## Short controls with the G451 executables

Each comparison uses identical physics and one executable per model. The small inputs contain stars by construction. They test changes in rank count and give no evidence of galaxy formation in G451.

| Measurement | [QUMOND 4 → 8](../g451_star_ranks_q_1896230/comparison.json) | [ΛCDM 8 → 16](../g451_star_read_1896461/comparison.json) |
| --- | ---: | ---: |
| Coarse steps at the two outputs | 192 → 200 | 2 → 4 |
| Stars at the two outputs | 83 → 85 | 75 → 126 |
| Population III updates | 676 | 153 |
| Positive Population III returns | 62 | 153 |
| Total stellar commits | 676 | 166 |
| Changes to the integer step of a Population III update | 0 | 0 |
| Maximum scaled difference in gas fields | 7.36 × 10⁻¹⁶ | 4.00 × 10⁻¹³ |
| Maximum scaled difference in gravitational fields | 7.39 × 10⁻¹⁶ | 2.27 × 10⁻¹⁴ |

The scaled difference is the maximum absolute difference divided by the maximum absolute reference value for each field and level, with a denominator floor of 10⁻³⁰. We then take the largest ratio. The comparison matches grid locations, particle IDs, new stars and cloud positions. All positive Population III returns were local to their receiving ranks. Transfers to remote ranks remain untested here.

Both ΛCDM integrations in [1896438](1896438/run.txt) completed. Slurm marked the job as failed because the [original comparison](1896438/compare.log) required the two recorded MPI counts to be equal. Jobs [1896448](../g451_star_read_1896448/comparison.json) and [1896461](../g451_star_read_1896461/comparison.json) read the same two outputs, verified each count and checked all other source bytes. All 153 updated stellar clocks differed in floating point, by at most 2.22 × 10⁻¹⁶ in code units. The maximum scaled differences for individual returned mass and energy were 4.52 × 10⁻¹³ and 2.53 × 10⁻¹³. Both arms found one black hole, with a final mass before feedback of about 1.90511 × 10⁶ solar masses. The QUMOND control gave identical clocks, returned mass and energy for each Population III update.

## Pending speed measurements and data

The replacement [ΛCDM test 1896315](1896315/policy.txt) and [QUMOND test 1895771](../g451_scale_check_1895780/q/policy.txt) were waiting in Grammar at the time of this record. Each will run four updates at the original redshift near 58.83. Measure agreement and elapsed time for each model against its own baseline before switching the production allocation. The [capacity checks](../g451_star_layout_1896170/checks.txt) include larger candidate layouts and cannot establish their speed.

The [Slurm record](slurm.psv) lists the attempts. The [cleanup manifest](cleanup.json) covers eight evaluated test outputs and five temporary copies of the small inputs. The original checkpoints, the active zoom restart files, run logs and executables remain in place. Each sibling result directory has a local grammar.sha256 for its compact files. The input and raw-data hashes refer to the original Grammar paths at the time of the tests.
