# G451 QUMOND cost to redshift 39 from four updates on 64 MPI ranks

The [64-rank restart](../g451_q4_64_1897270/policy.txt) read the original 16-rank checkpoint at z = 48.982. Steps 621 through 624 took 179.68, 121.13, 121.54 and 121.15 s. The first includes the change in MPI ownership. The next three averaged 121.27 s. The [Slurm record](slurm.psv) gives a total of 664 s including verification, initialization and one HDF5 dump.

At the [new endpoint](../g451_q4_64_1897270/summary.json), z = 48.716, the code found 48,554,269 leaf cells, no stars and no sinks. The peak hydrogen number density among cells with a tracer fraction above 0.5 was 0.02360 cm⁻³. This early gas distribution cannot supply a galaxy rotation curve. The [single-run check](../g451_q4_check_1897350/history64.json) verified the four time updates, the AMR leaf counts and the independent sums before and after stellar mass return. The maximum gravity residual was 9.483 × 10⁻¹⁰ or less. The matched 16-rank run (1897269) was still pending. The [spatial comparison](../g451_q4_check_1897338/README.md) awaits both runs.

## Relating scale factor to code time

The first forecast job, 1897381, stopped when the continuous Friedmann integral inferred a step up to 0.148% away from the recorded value. The simulation uses linear interpolation over 1,000 intervals. Job 1897404 linked a [small driver](../../tools/g451_q4_clock.f90) against the original compiled Friedmann routine. It used the density parameters and initial scale factor from the new checkpoint. The [reconstructed times](reconstruction.json) agreed at all five epochs within 3.56 × 10⁻¹⁴ in code units. Each measured increment was 0.0425. Both estimates of the total interval require 158 updates to reach a = 0.025.

## Conditional cost and production status

The [estimate](estimate.json) assumes the last three step times remain representative. For the entire interval from z = 48.982 to 39, the forecast adds 157 steps at that rate to 300.18 s for the first update and other work. This gives 5.37 h or 344 core hours on 64 ranks. Applying the largest slowdown previously seen on 16 ranks would raise this to 10.58 h. That scenario is not an upper bound. The [earlier forecast](../g451_budget_1890312/README.md) on 16 ranks was 19.63 h or 314 core hours. The forecasts exclude the queue. Their ratio cannot establish a measured speedup over the full interval.

At 11:54 KST on 30 December 2026, the ΛCDM production run had completed update 641 and reached z = 55.178. Three timing windows put its arrival at z = 48.982 between 19:32 and 19:39 KST. Jobs 1804893 and 1804895 still request the original 16 QUMOND and 8 ΛCDM ranks, respectively. The trial leaves both production jobs unchanged. Its temporary output is needed by 1897349 until the comparison finishes.

Use `sha256sum --strict -c grammar.sha256` in each job directory to verify the compact products. The raw and input manifests refer to the Grammar paths.
