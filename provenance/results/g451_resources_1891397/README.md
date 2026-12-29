# Resources for the G451 hydrodynamic restarts

Grammar job 1891397 ran the [resource check](../../tools/g451_resources.py)
on 30 December 2026. The [Slurm records](rss.psv) include seven
completed hydrodynamic integrations. Only the five restarts enter
the cost estimates. The two earlier fresh starts also contribute
to the memory estimates. No simulation or output dump was launched.

## Recorded memory

| Model | MPI ranks | GiB requested per rank | Largest sampled rank RSS in GiB | Current total request in GiB |
| --- | ---: | ---: | ---: | ---: |
| ΛCDM | 8 | 32 | 6.745 | 256 |
| QUMOND | 16 | 20 | 11.169 | 320 |

MaxRSS on the MPI step reports the largest recorded resident set
of one task. Accounting can miss short peaks. The values do not
measure aggregate memory or guarantee the peak at a later epoch.
The separate batch step never enters the rank maximum.

The [restart script](../../tools/g451_resume.sbatch) accepts a
16 GiB per CPU request for the G451 ΛCDM continuation from redshift
39 to 29 only. The script checks all five ΛCDM MPI steps again,
including jobs 1804836 and 1804895, before starting MPI. Twice the
highest measured rank RSS plus 2 GiB must fit. A new star, a
previous stellar birth, a sink, unexpected parent, missing accounting
or changed binary prevents the reduced launch. Reassess the mesh
growth and the actual parent before requesting the reduced allocation.
The standard 32 GiB request remains available. QUMOND keeps the
20 GiB request. The [tests](tests.log) use example accounting for
steps still pending and the real binary for the executable check.
No low-memory hydrodynamic restart has run.

## Wall time excluding the queue

The [previous forecast](../g451_budget_1890312/) describes the
extrapolation from four and twelve complete updates. Each interval
below uses rates from the most recent measured segment of the
corresponding model, including for intervals beyond the latest output.
The stress estimate applies the largest measured ratio of actual
duration to prediction for each model. The estimates do not include
a speed improvement from remapping QUMOND potentials.

| Model | Redshift interval | Estimated updates | Wall time in hours | Stress estimate in hours |
| --- | --- | ---: | ---: | ---: |
| ΛCDM | 58.832 to 48.982 | 200 | 12.24 to 12.37 | 12.43 |
| ΛCDM | 48.982 to 39 | 248 | 15.16 to 15.33 | 15.39 |
| QUMOND | 48.982 to 39 | 158 | 19.60 to 19.63 | 38.65 |
| ΛCDM | 39 to 29 | 320 | 19.55 to 19.76 | 19.85 |
| QUMOND | 39 to 29 | 180 | 22.30 to 22.33 | 43.98 |

The [numerical results](resources.json) also give two possible
intervals separated at redshift 34. The partition at 34 is a
forecast only. One common output at 29 remains preferable if the
measured costs and memory at 39 allow the entire interval. The
largest QUMOND slowdown would leave only about two hours of the
46 hour budget. The cost model has one validation interval in
ΛCDM and two in QUMOND. The stress estimates are not upper bounds.

## Scheduler state on 30 December at 01:23 KST

Job 1804836 was eligible and pending for priority with a 26 hour
minimum and a 46 hour maximum. The scheduler revised the projected
start several times. No hard start was established. Both redshift 39
jobs still depend on successful completion of 1804836. We allowed
Slurm to shorten the 46 hour limit of job 1804895 to a minimum of
34 hours for backfill. This is more than twice the 15.39 hour stress
estimate for ΛCDM. The QUMOND wall request remains 46 hours.

The live scripts for 1804836, 1804895 and 1804893 matched the original
revisions b5ace98b12f179c2001c85749f9c21247d74d39c and
0f94734c98e34b804c43d216366280fd8039a6d2 respectively, with the
latter revision covering both redshift 39 jobs. Slurm preserved the
dependencies and the allocation sizes. Job 1891436 waits for
1890337, the paired redshift 29 input check. The follow-up will
repeat the accounting analysis using the measured redshift 39
outputs. Its [batch script](job.sbatch) matched revision
f737f28f90e6cdda5fcc94e53a7efeffb4972677. Neither check submits
another job. The simulation at redshift 29 remains unsubmitted.
