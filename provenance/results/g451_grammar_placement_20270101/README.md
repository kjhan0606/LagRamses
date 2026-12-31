# Grammar placement for G451

After verification of the [G451 L13 initial conditions](../g451_l13_ic_pair_1912083/),
scheduler preflight found additional placement options for the G451 reader
and evolution jobs. The [queue record](placement.tsv) lists the partitions
added to the pending jobs on 1 January 2027.

The job IDs, MPI ranks, memory, wall limits and registered dependencies
were checked after the updates. The paired (z=39) analysis still uses
`afterok:1913267`. The scheduler showed both evolution jobs as pending at
02:48:54 KST and estimated their starts at 08:02:05 KST on 2 January.
