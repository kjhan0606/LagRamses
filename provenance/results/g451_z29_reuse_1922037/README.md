# G451 follow-up after an unsupported comparison at redshift 49

The [L13 planner](../../tools/g451_l13_restart.sbatch) schedules the
redshift 39 integrations as soon as it registers the redshift 49
writers. That step proceeds independently of the stellar measurement.
If the first L13 projection at redshift 49 has a declining branch at
low baryonic acceleration but the two resolutions lack common support,
the search continues along this existing sequence. In particular, if
the redshift 39 projection fails to qualify, the [scheduled redshift 29
comparison](../g451_z49_regrid_budget_1921437/registration.psv) is
still active.

The [previous code](before.txt) could ask for that L12 redshift 29
calculation a second time. Both requests would claim the same restart
directory. The directory check prevents a second submission but can
stop the follow-up. For a later candidate, the old search could also
skip the scheduled redshift 29 checkpoint and start from redshift 39.
We reproduced these decisions with [synthetic records](replay.py).
No duplicate hydro calculation was observed.

The [new follow-up](../../tools/g451_joint_resume.py) passes the original
redshift 29 registration to the [selection code](../../tools/g451_first_rar.py).
The [replay](after.txt) and [full sequence](matrix.json) give the following
decisions after a failed redshift 49 comparison.

| First eligible L13 projection | L12 control |
| --- | --- |
| Redshift 39 | Use the existing redshift 39 comparison |
| Redshift 29 | Use the existing redshift 29 comparison |
| Redshift 24 through 0 | Verify the scheduled redshift 29 writers and advance from them |
| No eligible epoch by redshift 0 | End the search without a measurement |

A distinct case occurs when the L13 planner actually stops after a usable
redshift 39 projection and the joint measurement then fails. The new
search in that case starts from the measured L12 redshift 39 control.
The [tests](tests.txt) cover both histories, including the case in which
the redshift 29 writers have yet to register. We also ran the [analysis
tests](suite.txt), [reader tests](reader.txt) and [isolated staging
test](staged.txt). The [13 synthetic histories](matrix.py) test scheduling
logic. They give no information about when stars will form in G451.

## Grammar deployment

[Job 1922037](binding.json) replaces the unstarted registration 1922012.
It waits for job 1921447, requests one CPU and 2 GiB for ten minutes,
and uses [the same batch script](preflight.json). The [four changes](changes.txt)
between the two Git revisions cover the search, follow-up and their tests.
We preserved the current acceleration comparison, including its velocity
uncertainty calculation. This change adds no snapshot, backup or hydro job.

The [original queue](before.psv), [subsequent queue](after.psv) and
[accounting](accounting.psv) document the replacement. The scripts and
replay inputs are in `/gpfs/kjhan/RAR_QUMOND/analysis/g451_z29_reuse_NTtpY3V2`.

At 01:28 KST on 2 January 2027 the [Slurm estimates](starts.psv) put
the L13 ΛCDM and QUMOND starts at 23:22 on 2 January and 04:36 on
3 January, respectively. Adding the [pilot durations](../g451_llf_outlook_1921718/)
of 18.14 and 23.41 hours puts the later output near 04:01 KST on
4 January at redshift 84.47. Both starts were pending. This time
can shift with queue estimates and the measured cost of the new runs.
