# Grammar placement for G451

After verification of the [G451 L13 initial conditions](../g451_l13_ic_pair_1912083/),
scheduler preflight found additional placement options for the G451 reader
and evolution jobs. The [queue record](placement.tsv) lists the partitions
added to the pending jobs on 1 January 2027.

The job IDs, MPI ranks, memory, wall limits and registered dependencies
were checked after the updates. The paired (z=39) analysis still uses
`afterok:1913267`. The scheduler showed both evolution jobs as pending at
02:48:54 KST and estimated their starts at 08:02:05 KST on 2 January.

## L13 input preparation

At 02:53 KST the two preparation jobs gained access to the
`normal2` partition. With the same resource requests, Slurm's
`--test-only` estimates were 01:48:53 KST
on 2 January in `normal2` and 09:25:53 KST on
4 January in the original partition set. The [preflight table](preparation.tsv)
separates the test estimates from the state of the live jobs. Both
jobs kept their IDs, resources and priority. The two first-step
integrations still wait for job 1912085.

## Production queue check

The scheduler preflight for the 32-rank ΛCDM job 1913267
reported an immediate slot in `normal1` at 02:52:45 KST.
With the live job assigned to `normal1` alone, Slurm estimated
08:05:44 KST on 2 January. We restored all three permitted
partitions. At 02:59 KST the job was pending and Slurm estimated
08:02:05 KST on 2 January. The live job ID, resource request
and dependency of the paired analysis were verified.
