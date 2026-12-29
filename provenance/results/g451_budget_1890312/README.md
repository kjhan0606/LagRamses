# G451 runtime through the fourth QUMOND output

Grammar job 1890312 read the logs and [Slurm records](accounting.txt)
of five successful restarts. The [measurements](budget.json) stop at
the saved update. Time spent after the saved update, including a possible
extra gas step after a periodic dump, enters the wall budget once.
No new snapshots or backups were written.

## Test on earlier intervals

We used only preceding segments to estimate the cost of reaching each
known endpoint. For ΛCDM we extrapolated the growth of log a per update.
For QUMOND we integrated the supercomoving time between the two epochs
with the density parameters from the corresponding output. We used
the last four and twelve updates before the final increment, since a
scheduled stop can shorten the final increment. The cost of the first
update plus the time after the checkpoint comes from the largest such
sum in the preceding runs of the same model.

| Model | Job | Forecast with 4 updates (h) | With 12 (h) | Actual wall time (h) |
| --- | ---: | ---: | ---: | ---: |
| ΛCDM | 1804770 | 12.36 | 12.06 | 12.42 |
| QUMOND | 1804769 | 7.69 | 7.72 | 15.20 |
| QUMOND | 1804835 | 16.80 | 17.05 | 17.50 |

The largest QUMOND discrepancy occurred even though both estimates
gave the observed 160 updates. The cost of each update can change
considerably across restarts. The logs alone do not establish why.

## Forecast and next restart

| Model | Interval in redshift | Updates | Estimated run time (h) | With the largest previous slowdown (h) |
| --- | --- | ---: | ---: | ---: |
| ΛCDM | 58.832 to 48.982 | 200 | 12.24–12.37 | 12.43 |
| QUMOND | 48.982 to 39 | 158 | 19.60–19.63 | 38.65 |

These are different segments. They exclude time in the queue. The
last column scales the longer estimate by the largest observed ratio
of measured to forecast time for the same model, with a minimum factor
of one. A single ΛCDM comparison and two QUMOND comparisons cannot
supply confidence intervals. No estimate assumes a faster gravity solver.

Grammar accepted job 1890337 with successful completion of 1804895 and
1804893 as prerequisites. It will check both z = 39 checkpoints,
recompute costs against the 46 hour and 512 update limits, and prepare
candidate inputs for a single output at a = 1/30 in each model. It
cannot submit or run a simulation. Recheck the measured pair, actual
storage and solver settings before launching either continuation.

The [batch script](https://github.com/kjhan0606/LagRamses/blob/21d70f87141af41f4c6a95174bc0bbc7f9aaea6b/provenance/tools/g451_budget.sbatch)
and [estimator](https://github.com/kjhan0606/LagRamses/blob/21d70f87141af41f4c6a95174bc0bbc7f9aaea6b/provenance/tools/g451_budget.py)
use the [recorded revision](revision.txt). The script stored by Slurm
for 1890337 matched the revision. The original manifests refer to
`/gpfs/kjhan/RAR_QUMOND/analysis/g451_budget_1890312` and its source
runs. The local archive covers the small result files.
