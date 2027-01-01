# G451 L13 allocation and queue order

The G451 production jobs use 32 MPI ranks for ΛCDM and 64 for QUMOND.
Both request 16 ranks per node. Grammar charges 25 GiB per rank for
ΛCDM and 24 GiB per rank for QUMOND. The first-step pilots used
9.79 and 9.16 GiB per rank, respectively. The larger production
requests provide headroom for mesh evolution.

We compared two Slurm test-only requests at the same rank counts,
memory, and wall-time limits. The flexible request lets Slurm
distribute the ranks and keeps the memory requirement per rank.
The estimates below are in KST on 3 January 2027.

| Model | Fixed placement | Flexible placement | Earlier in the probe |
| --- | --- | --- | ---: |
| ΛCDM | 22:18:20 | 13:14:41 | 9 h 4 min |
| QUMOND | 21:55:20 | 13:14:41 | 8 h 41 min |

The one-hour flexible probes gave the same projected start as
the corresponding production probes. The flexible QUMOND example
in the table placed 64 ranks across 12 nodes. The first-step timing
used four nodes, so the change in completion time also depends on
the communication cost. The [launcher probe](launcher-probe.txt) repeats
the resource test with the pinned production script for future
flexible jobs. Both native writers currently lack a Slurm start
forecast.

The pending second, third, and fourth directions of the imposed-field
experiment now have a nice adjustment of 100. The first waiting
direction had a higher scheduler priority than either production
writer. The [before and after records](queue-and-placement.txt) show
the new order and the production jobs' dependants. The production
writers 1915476 and 1915477 supply the first common report and the
paired restart planner.

## Trial of shorter windows and normal1

At 17:40 KST on 1 January, Grammar returned the same start estimate
within each layout for the 5, 12, and 28 hour ΛCDM requests. The
5, 14, and 36 hour QUMOND requests likewise gave the same estimate
within each layout. Each probe kept the model's rank count and
memory allowance per rank. Dividing the integrations would add a
restart and a checkpoint in each branch without an earlier start in
the probes.

The next test-only requests used the original memory and task
placement on one partition at a time. The listed dates are Slurm
probe estimates in KST.

| Partition | ΛCDM estimate | QUMOND estimate |
| --- | --- | --- |
| normal1 | 1 Jan 23:31:54 | 1 Jan 23:30:54 |
| normal2 | 3 Jan 10:18:48 | 3 Jan 10:15:48 |

We moved the two pending job IDs to normal1 at 17:42:14. Scheduler
evaluations at 17:42:35, 17:43:36, and 17:44:35 left both starts
unknown. At 17:44:49 we restored access to normal, normal1, and
normal2. Both jobs kept the same ranks, memory, time limits, and
eligibility timestamp of 06:29:17. We verified the dependencies of
the paired report 1915482, the continuation 1919164, and the timing
jobs 1916034 and 1916036.
