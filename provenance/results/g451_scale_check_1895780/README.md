# G451 MPI scaling at the third common output

The [continuation script](../../tools/g451_resume.sbatch) sets eight MPI ranks for ΛCDM and sixteen for QUMOND and restores the Hilbert domains saved by each rank. These allocations follow the early gas tests. The timings below do not establish an optimum. The production jobs and their dependencies are unchanged.

## Checkpoints and reference times

The [repartitioning script](../../tools/g451_repack.py) reads the pre-stellar output 00003 of each 25 cMpc/h zoom at z ≈ 58.832. It checks the original owners, partitions the Hilbert curve at level 8, and writes a separate restart. It then reopens each copy, reverses the permutation and checks the arrays against the originals. The tests cover this epoch only. The highest occupied level is 12 and the configured ceiling is 20.

| Model | Source job and step | Repartition job | MPI ranks | Peak / mean oct count | Arrays checked | File bytes |
| --- | --- | --- | --- | --- | ---: | ---: |
| ΛCDM | 1804770, 572 | [1895712](../g451_repack_1895712/layout.json) | 8 → 32 | 1.00117 → 1.00239 | 327 | 17,016,526,600 |
| QUMOND | 1804769, 480 | [1895711](../g451_repack_1895711/layout.json) | 16 → 64 | 2.65457 → 1.00534 | 339 | 10,852,321,432 |

Both jobs completed. The copies add 25.95 GiB at the existing epoch. Different ownership can change roundoff, solver iterations and communication. A balanced oct count alone gives no measure of elapsed time.

Grammar job 1895780 checked the first four updates of the two historical continuations. After omitting the first update, the mean time per coarse step was [204.84 s for ΛCDM](l/baseline.json) in 1804836 and [435.33 s for QUMOND](q/baseline.json) in 1804835. Compare each model with its own reference. Hardware placement, rank count and ownership may all affect the result.

## Earlier QUMOND test at fixed rank count

In job 1892173 the 16-rank trial changed the partition and how the solver remapped the initial guess. It completed four updates but failed the first overlap check before the reference arm ran. Job 1895780 [reproduced the failure](diagnostics.json). Two momentum components exceeded the relative tolerance of 1e-7. The largest relative difference was 7.98e-7 and the largest absolute difference was 7.40e-19 in code units. Relative differences in gas mass, energy and tagged mass were below 4e-14 for that update. The maximum relative change in the global rms acceleration amplitude over four updates was 4.04e-12. This statistic cannot establish local force agreement. The production criterion remains unchanged.

## Follow-up jobs submitted on 30 December 2026

| Grammar ID | Test | Resources | Effective input and output policy |
| --- | --- | --- | --- |
| 1895769 | ΛCDM, four updates | 32 × 12 GiB, 1 h | [input](l/effective.nml) and [policy](l/policy.txt) |
| 1895771 | QUMOND, four updates | 64 × 8 GiB, 1 h | [input](q/effective.nml) and [policy](q/policy.txt) |
| 1895796 | QUMOND, missing reference for 1892173 | 16 × 20 GiB, 75 min | [input](control/effective.nml) and [policy](control/policy.txt) |

At 08:50 KST, Slurm listed all three jobs as pending. Their submitted scripts matched the staged files byte for byte. Each run uses shared resources, one thread per rank and no scheduled snapshots or backups. The two [scaling runs](../../tools/g451_scale.py) use the corresponding production executables and physics. The [16-rank control](../../tools/g451_control.sbatch) uses the executable from 1892173 to compare the sampled fields in two different allocations. It cannot reverse the earlier failure. No new configuration is approved for production by these checks.

`artifacts.sha256` covers the completed diagnostic. `staged.sha256` covers the archived inputs, scripts and reference tables. The per-run input manifests refer to the original run directories on Grammar.
