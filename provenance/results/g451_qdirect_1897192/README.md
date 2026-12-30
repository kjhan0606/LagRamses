# Native QUMOND restart for G451 at redshift 48.982

Job 1897192 read the original [16-rank checkpoint](policy.txt) on 64 MPI ranks. The input file had no live particles, stars or sinks. The [build](../g451_qdirect_build_1897171/) replaced only the HDF5 reader in the G451 QUMOND executable. The [reader](../../../patch/lagRamses/restore_hdf5.f90) requires an explicit request on all ranks, the synchronized source configuration, the original level cap, a periodic Hilbert mesh and no stellar or sink history. The default still restores the saved domains.

The [trial](../../tools/g451_qdirect.sbatch) used the same [effective input](effective.nml) as the two [reference runs](../g451_wide_1896821/README.md). All three advanced step 621 and suppressed new snapshots and backups. They began with 48,559,365 leaf cells and ended with 48,556,740 after refinement and coarsening. The solver read the same proper time and advanced the same interval in code time. The [measurements](measurement.json) report four solutions of the gravitational field.

## Timing

| Checkpoint | MPI ranks | Initialization (s) | First update (s) |
| --- | ---: | ---: | ---: |
| [Original](original16.txt) | 16 | 34.14 | 640.77 |
| [Repacked](repacked64.txt) | 64 | 25.01 | 171.52 |
| [Original, repartitioned at restart](direct64.txt) | 64 | 25.80 | 170.83 |

The direct trial spent 4.81 s balancing the grid in its first update. Each timing includes the independent high-precision sums. The jobs ran on different allocations. These first updates cannot establish sustained speed or the cost of evolution after the first stars.

## What agrees

The largest relative change in the rms acceleration across the four solves was 4.00 × 10⁻¹⁵ against the original run and 6.66 × 10⁻¹⁶ against the repacked run. The maximum solver residual was 9.49 × 10⁻¹⁰ or less in the direct trial. The [comparison](comparison.json) measures aggregate quantities. It cannot establish agreement of the force at each individual cell.

Before stellar mass return the ordinary sum gave a relative change of up to 2.04 × 10⁻⁶ in a component of the nearly cancelling net gas momentum against the 16-rank control. The [independent sum](../../tools/g451_wide.py) on the same leaves reduced this to 1.93 × 10⁻¹² or less. The two high-precision sums of each of gas mass, energy and tracer mass gave identical results after conversion to double precision. All 19 integrated gas fields passed the independent comparison. The ordinary sums also passed against the repacked 64-rank control.

The [diagnostic](../../tools/g451_qdirect.py) records the original failed production comparison separately. It does not promote this binary or change the jobs queued for redshift 39. A production switch needs a comparison robust to cancellation over multiple steps. The test covers a pre-stellar gas distribution alone.

Verify both job archives with `sha256sum --strict -c grammar.sha256` in each directory. The input and raw log digests refer to the original Grammar paths.
