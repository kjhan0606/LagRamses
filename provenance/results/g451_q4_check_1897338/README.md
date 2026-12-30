# G451 spatial checks for the QUMOND restart

The [one-step comparison](../g451_qdirect_1897192/README.md) measured the amplitude of the acceleration integrated over the whole volume. An equal amplitude could mask a local change in the force. The [cell comparison](../../tools/g451_q4_cells.py) therefore pairs octs by level and all three integer coordinates. It checks the child masks before comparing each leaf. It uses the same child index at a given oct centre for the two layouts. The [gravity writer](../../../patch/lagRamses/backup_hdf5.f90) stores the three force components and the scalar potential. The code also compares all 19 hydrodynamic variables and derives velocity from momentum density divided by gas density.

## Check on a known permutation

Grammar job 1897338 read the original 16-rank output at step 621 and the [reordered 64-rank copy](../g451_migrate_1896632/migration.json) before any time update. The permutation moved 6,920,555 oct rows. The [comparison](cells.json) matched all 48,559,365 leaves. Of these, 30,893,150 had a gas tracer fraction above 0.5. All compared values agreed exactly. The rms acceleration in code units was 1.49698480609 × 10⁻⁵ across the complete volume and 1.64854597866 × 10⁻⁵ in the tagged region. This test checks coordinate matching and field extraction. It does not compare independently evolved states.

The same job also reread the [16-rank](history16.json) and [64-rank](history64.json) logs of the earlier, independent one-step runs. The [time comparison](history.json) reports the errors from ordinary summation separately from the independent sums of 19 integrated gas quantities. Only the two time points immediately before and after stellar mass return use the independent sum. The diagnostic requires an empty stellar and black hole catalogue.

## Application to a new endpoint

The same [batch script](../../tools/g451_q4.sbatch) starts jobs 1897269 and 1897270 from the original 16-rank file. Both use [build 1897171](../g451_qdirect_build_1897171/) and step from 621 to 625. Job 1897349 depends on both succeeding. It compares four time updates and reads a single temporary output per run. These outputs are independent of the production chain. Only after this comparison can the two temporary files be released.

For each level and field, the code divides the maximum absolute difference by the largest absolute reference value with a floor of 10⁻³⁰. For each vector it reports the maximum error relative to the peak amplitude at that level, the maximum local fractional error for nonzero reference vectors and the volume-weighted relative L2 norm. The scaled errors and L2 norms must be at most 10⁻⁷. The reported maximum local fractional error has no cut. It can become large where the vector nearly vanishes. The two runs must agree on the cell selection. A passing spatial comparison also requires that each saved rms acceleration agrees with the solver log.

Run `sha256sum --strict -c grammar.sha256` here to verify the compact Slurm products. Input and parent digests refer to the archived Grammar folders.
