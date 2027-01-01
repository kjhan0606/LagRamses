# G451 on Grammar, 2 January 2027

At 04:16:51 KST both [integrations](slurm.psv) were advancing. The
[particle counts](status.json) showed no stars or sinks and no cells
at the star formation level in either run. The finest levels were 13
in ΛCDM and 12 in QUMOND. These counts refer to different epochs.
They cannot establish a difference in disc formation or give a
rotation radius.

| Model | Job | MPI ranks | Latest redshift | Target | Mean time per step | Steps left | Approximate arrival, KST |
|---|---|---:|---:|---:|---:|---:|---:|
| ΛCDM | 1913267 | 32 | 44.638 | 39 | 75.97 s over 12 intervals | 147 | 07:22 |
| QUMOND | 1913546 | 64 | 38.643 | 29 | 121.32 s over 4 intervals | 174 | 10:08 |

QUMOND restarted at 04:01:49 from the validated redshift 39 output
of job 1910324. Its input is
`/gpfs/kjhan/RAR_QUMOND/runs/g451_z29_q_1913546/effective.nml`.
The ΛCDM input is
`/gpfs/kjhan/RAR_QUMOND/runs/g451_z39_l_1913267/effective.nml`.
The checksums in [status.json](status.json) identify both inputs.
The [queue](latest.psv) also shows the separate common-level tests.

## When can both outputs reach redshift 29?

The ΛCDM restart depends on a successful output at redshift 39 and
the paired checks in job 1923171. The ΛCDM job to redshift 29 had
yet to be submitted. At the last 12-step rate we estimate 320 further
updates in 6.77 hours after the restart. With no delay between the two
integrations, both models would reach redshift 29 around 14:09.
Using four recent ΛCDM intervals instead gives 14:28. A one-hour
handoff shifts those estimates to 15:09 and 15:28. The handoff includes
writing and verifying the output, the joint analysis and the next
queue wait. The actual delay could be much longer. The forecast
excludes output validation at redshift 29.

[Replay the forecast](replay.py) with `python -IsB replay.py` and
compare the result with [forecast.json](forecast.json). The script
checks the two jobs against the archived Slurm records and reads
[recorded clocks](clocks.json). It uses the existing model-specific
expansion intervals and excludes startup from the measured rates.
The future ΛCDM restart includes one full initial step at the cost
measured in the current allocation. The bounds for each rate reflect
the gap between the logged solver time and the allocation clock.
Future refinement or a change in processor placement can alter both
the step count and the rate.

## How the next outputs will be checked

The [pinned revision](revision.txt) groups the two-model measurements,
RAR analysis, resolution checks and any continuation in a single
two-CPU job at each matched redshift from 29 through 4. The former
schedule called for three analysis allocations at each of seven
epochs and six separate submissions to plan the next restart.
If the pair reaches redshift 4, seven allocations replace those 27.
The two hydrodynamic integrations still run separately. The count
excludes independent analyses and offers no guarantee of queue time.

The [new batch script](../../tools/g451_epoch_chain.sbatch) checks the
two writers before evaluating the diagnostics. An invalid pair stops
the restart. A failed optional measurement is logged and provides no
evidence for a rotation curve. At redshifts 19, 14, 9 and 7 the
[controller](../../tools/g451_forward.py) checks whether both galaxies
qualify for a comparison in a stellar reference frame. A successful
review pauses the automatic sequence for analysis. The current
sequence ends at redshift 4.

| Function | Previous job | Current job | Requires success of |
|---|---:|---:|---:|
| Redshift 39 pair and continuation | 1922515 | 1923171 | 1913267 |
| Rotation history | 1922517 | 1923173 | 1923171 |
| Register the redshift 29 rotation measurement | 1922519 | 1923175 | 1923171 |
| Gas circulation | 1922521 | 1923177 | 1923171 |
| Velocity shear | 1922523 | 1923179 | 1923171 |
| Plot velocity shear | 1922525 | 1923181 | 1923179 |

We compared [Slurm requests](resources.json), command lines, scripts
and dependency IDs before releasing the held replacements. The
[accounting record](accounting.psv) confirms zero seconds for every
superseded job. See [before](before.psv), [during](switch.psv) and
[after](after.psv). The [trial for redshift 29](epoch_trial.json)
only exercised the Slurm submission interface using example IDs.
The real pair will depend on the verified writers. The trial provides
no estimate of when that future job will run.

The [140 regression tests](tests.txt) include simulated controller
calls and failure paths. We also recreated five script environments
in isolation and reran the [RAR and resolution suites](isolated.txt),
which overlap with the larger suite. [Restart tests](staging.json)
used example headers. These tests launched no integrations and wrote
no snapshots. The later changes to feedback-age checks in revision
`8d96d9c39` are outside this registration.
