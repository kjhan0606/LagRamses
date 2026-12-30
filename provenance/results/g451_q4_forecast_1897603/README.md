# Time to the next matched G451 outputs

The [field comparison](../g451_q4_check_1897349/README.md) supports a 64-rank QUMOND restart for the gas state saved at redshift 48.982. The [Slurm records](slurm.psv) sample one allocation per layout. The table shows the [measured times and conditional projections](forecast.json) on 30 December 2026.

| QUMOND run | 16 ranks | 64 ranks |
| --- | ---: | ---: |
| Grammar job | 1897269 | 1897270 |
| First update (s) | 646.71 | 179.68 |
| Mean of next three (s) | 449.67 | 121.27 |
| Elapsed time including verification and I/O (s) | 2,125 | 664 |
| Largest sampled memory per MPI rank (GiB) | 10.00 | 2.03 |
| Projected time to redshift 39 (h) | 19.83 | 5.37 |
| Projected core hours | 317.2 | 343.8 |

The [compiled Friedmann table](../g451_q4_cost_1897404/reconstruction.json) gives 158 updates from redshift 48.982 to 39 at the current time step. We add the measured cost of startup, the first update and other work to 157 times the mean of the next three updates. The 64-rank layout advanced 3.71 times faster after startup. For the entire interval the projected gain is 3.69 at 8.4 percent more core hours. An extra 14.45 hours of queue delay for the 64-rank layout would consume the QUMOND time saving. Queue waits in the two trials do not predict future waits. Changes in refinement, time step or solver work can change both projections.

## Production status at 12:47 KST

The [production log sample](forecast.json) ended at ΛCDM update 656 and redshift 54.425. The most recent four, twelve and 84 updates put the next matched output at redshift 48.982 between 19:28 and 19:32 KST. The ΛCDM run on eight ranks would then take about 14.44 to 14.54 hours to reach redshift 39. The existing allocations would give both outputs by about 15:18 to 15:21 KST on 31 December if both jobs start immediately and the rates hold. With 64 QUMOND ranks and eight ΛCDM ranks, ΛCDM would set the finish time, around 09:55 to 10:04 KST on 31 December under the same assumptions.

We checked both [queued commands and dependencies](continuations.txt) against the [submitted revision](https://github.com/kjhan0606/LagRamses/blob/0f94734c98e34b804c43d216366280fd8039a6d2/provenance/tools/g451_resume.sbatch). Each stored script requires the old MPI size, copies its parent executable and sets `RAR_HDF5_PRESERVE_HILBERT=1`. A change to the Slurm task count alone would fail. Jobs 1804893 and 1804895 still request 16 QUMOND ranks and eight ΛCDM ranks. They feed the paired analyses and the redshift 29 dispatcher. The forecast left this chain unchanged. The [ΛCDM 32-rank comparison](../g451_l4_check_1897587/README.md) has its own dependency and does not control either production job.

Use `sha256sum --strict -c grammar.sha256 continuations.sha256` here to check the forecast and the queue record.
