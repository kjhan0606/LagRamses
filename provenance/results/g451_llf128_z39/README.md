# G451 LLF restart timing from redshift 39

[Grammar job 1926941](jobid) replays the first six coarse updates
of ΛCDM run 1923828. It uses 128 MPI ranks instead of 32. The
[queue](queue.txt) shows that it has lower priority and no production
dependency. The [scheduler test](preflight.txt) did not submit a job.
The script held by Slurm matched [the submitted script](job.sbatch)
byte for byte. At registration the replay had not started.

## Inputs and stopping point

The [working directory](directory.txt) is isolated from production.
The job reads the step 1020 snapshot written by 1913267. On 32 ranks
the writer's Hilbert domains are available. On 128 ranks the same
reader redistributes the data. Both use the same executable, SSP
tables, level 20 ceiling, adaptive refinement, LLF flux, slope type 9,
cooling and heating, enrichment and feedback settings. Both disable
dust and radiation transfer. The parent has 51,043,042 CDM particles,
52,521,337 leaves and zero stellar births and sinks.

Only two lines differ in the [namelist](effective.nml). The stop is
1026 and the one scheduled output at a = 1.1 lies outside the trial.
The periodic dump and backup intervals are both one billion steps.
We expect no new snapshots or backups. The job checks for at least
2 GiB of workspace and aborts if additional output directories appear.
Free space at staging was 63,702,887,825,408 bytes.

## Interpretation

The [comparison](measure.py) reads the first six complete updates of
the original log and checks restart identity, time, particle and leaf
counts and the global inventory. As in the [previous trial](../g451_l4_check_1897595/),
the count of visits across levels depends on domain ownership. The
comparison skips that counter. The reference passed a self-comparison
and five corruption tests. The mean timing excludes the first update.
The cumulative timing includes initialization through the last update.

These tests can identify a candidate layout for a subsequent field
comparison. They cannot authorize a change of production layout or
establish cell and particle equivalence. The current ΛCDM writer and
the paired controller keep their existing allocations and dependencies.
