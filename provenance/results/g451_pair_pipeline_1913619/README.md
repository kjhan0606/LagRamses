# Matched G451 analysis at redshift 39

Grammar job 1913619 waits for the [ΛCDM checkpoint](../g451_llf32_restart_1913181/)
from job 1913267. It runs the mass census and paired gas analysis concurrently
on two CPU cores. After both pass, the same allocation measures the rotation
extent and registers the next ΛCDM calculation. The redshift-29 pair includes
the [already registered QUMOND continuation](../g451_q29_advance_1913546/).
The analysis reads saved snapshots and writes compact tables.

The [recorded submission](submission.psv) requests two CPU cores, 10 GiB, and
up to 30 minutes. It uses source revision
`529eb5d9780affdc2796934c355a55adb0527f37`. The mass, kinematic, and subsequent
planning steps use separate result directories under
<code>/gpfs/kjhan/RAR_QUMOND/analysis</code>. The [accounting](slurm.psv) records
the cancellation of pending jobs 1913271, 1913272, 1913273 and 1913547 after
their functions were transferred to this job.

## Replay at redshift 48.98211

Grammar job 1913594 replayed the mass, kinematic, and rotation analyses on
the verified step-621 pair. All three workers succeeded in 2 min 10 s.
The archived mass, measurement, and rotation JSON agreed with the previous
results, as did the uncompressed kinematic sample table. See the
[comparison](replay_comparison.txt) and [worker exits](replay_workers.psv).
The fixture run separately exercised registration of the next pair and
recovery from an already completed joint analysis.
