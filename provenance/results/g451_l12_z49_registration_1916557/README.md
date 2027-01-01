# G451 common-input L12 continuation to redshift 49

Grammar job 1916557 waits for the L12 redshift-71 planner, job
1915742. It then registers the continuation after both lower-resolution
outputs pass their checks. The continuation uses the L12 view of the
G451 L13 initial-condition hierarchy. It follows the native checkpoints,
keeps the matched HLLC transport through the reference epoch, and targets
the same scale factor as the L13 sequence, 0.020007157295233967.

The [timing replay](legacy-budget.json) used the completed L12 histories
to estimate 24.23 hours for ΛCDM and 32.67 hours for QUMOND from redshift
71.08 to 48.98. With the planner's time margin, the QUMOND job would
request 50 hours, above the 46-hour limit. Using those histories, the
latest shared intermediate output is near redshift 50.22. The live
planner recalculates the interval from the verified redshift-71
checkpoints and measured CPU times. Each segment schedules one
checkpoint per model and zero backups. The historical snapshots give
27.87 GB per pair and a storage check of 64.33 GB for the intermediate
pair and its continuation.

The [registration](registration.job) was verified in Slurm. The test
suite passed 19 cases. The [scheduler fixture](registrar-fixture.jsonl)
checked that a successfully completed writer releases its dependency.
It also checked that both new native outputs must complete before the
planner starts the remaining part of a split interval. The registered
continuation supplies the lower-resolution comparison at redshift 49.
