# G451 QUMOND continuation to redshift 29

Grammar job 1913486 restored the verified redshift-39 QUMOND file
from [job 1910324](../g451_z39_validation_1910324/) on the saved
64-rank Hilbert domains. It advanced from step 779 to step 781 in
6 min 34 s. The restored gravitational acceleration RMS equalled
the saved RMS at the precision of the log. The check verified the
gas and tracer masses and the empty stellar and sink inventories.
It wrote zero snapshots and backups. The peak task RSS was
1.96 GiB. See the [overlap](restart_overlap.json),
[two-update check](restart_check.json) and [Slurm record](slurm.psv).

Job 1913546 advances the same QUMOND model to redshift 29. It uses
64 MPI ranks and 6 GiB per rank, with an 11-hour limit. The verified
parent run projects about 7.2 hours of execution. The
[production input](effective.nml) schedules one output at
a = 1/30, estimated at 10,883,748,248 bytes, with zero backups.
The initial free-space check found 27,069,165,600,768 bytes.
The job recreates this input in
<code>/gpfs/kjhan/RAR_QUMOND/runs/g451_z29_q_1913546/effective.nml</code>
and checks its digest before starting MPI. The force solver,
hydrodynamics and source terms carry over from redshift 39.

The new [paired controller](deployment.psv), 1913547, waits for the
redshift-39 mass and kinematic measurements from jobs 1913271 and
1913272. It can schedule the next ΛCDM interval while QUMOND is
pending or running. The redshift-29 measurement requires both
integrations and checks the parent identity in each model. The
fixture replay verified that the controller reuses the submitted
QUMOND job, checks that its input matches the staged pair, and
submits one ΛCDM continuation. It rejected an altered QUMOND input.
The old pending controller 1913274 was cancelled after its successor
was registered with the same redshift-39 prerequisites.

[Grammar 1913619](../g451_pair_pipeline_1913619/) has since replaced
controller 1913547. The joint job performs the two redshift-39
measurements and registers the next interval after both pass.
QUMOND job 1913546 keeps its existing submission.
