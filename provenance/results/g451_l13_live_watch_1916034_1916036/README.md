# G451 L13 production start and first-output forecast

Grammar job 1916034 waits for the actual start of QUMOND job 1915477.
Job 1916036 reads both writers 150 minutes after the later start.
It can take one further reading if too few updates have finished.
Both jobs read accounting and logs. The new records use the same
status branch as the verified first-common-output report. The
existing hourly monitor checks the new records for this job pair.
[Slurm dependency reference](https://slurm.schedmd.com/sbatch.html#OPT_dependency).

The forecast reads complete updates with sequential step numbers
and increasing scale factors. It uses the most recent four and
twelve intervals when available. The two estimates use logarithmic
expansion for ΛCDM and supercomoving time for QUMOND. The later
projected finish determines the expected common output. The record
includes the count of remaining steps and the time left in the
allocation. Its target is the first common scale factor, corresponding
to redshift 84.47.

We replayed the completed L12 logs from jobs 1801900 and 1801899
with the final 33 updates withheld. The forecast for the pair was
1.959–1.974 hours. The slower branch actually took 1.923 hours
to reach the common output. The [replay data](replay.json) give
each model and timing window. The reader also recognized a complete
step in each L13 pilot log and verified that the pending L13 writers
produce no start signal. Eighteen existing regression tests passed.

The [registration](jobs.psv) and [queue record](slurm.psv) identify
the two observer jobs and the native writers. The observations require
no simulation snapshots or backups.
