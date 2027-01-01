# G451 restart timing at 02:07 KST on 2 January 2027

Both integrations were [waiting for allocation](queue_020710.psv).
The [live report](status_020710.json) therefore has no production rate.
The two short tests predict about 4.94 hours to redshift 39 for
Lambda CDM and 6.54 hours to redshift 29 for QUMOND. These estimates
include solver startup. They exclude the queue, final output and
validation. Only the second update in each test measures the rate
after startup. The earlier [QUMOND estimate](../g451_z39_q_diagnosis_1913386/q_z29_budget.json)
used the final updates of the preceding integration.

The [replay](replay.py) checks the hashes of the logs and verifies that
changing only the output scale factor and step limit in the test inputs
reproduces the expected production input hashes. We also replayed
158 completed updates of QUMOND job 1910324 to redshift 39.
After five updates the preceding four predicted 22,050 seconds left.
The solver took 21,964 seconds. This single [comparison](clock_replay.json)
does not bound errors for later epochs or different allocations.
The software [tests](tests.txt) cover the reporting logic.

For a new sample on Grammar, run these commands in this directory.

```bash
temp_dir=$(mktemp -d)
sacct -XP -j 1913267,1913546 -o JobIDRaw,JobName%50,State,ElapsedRaw,Start,End,TimelimitRaw,AllocCPUS,ExitCode >"$temp_dir/slurm.psv"
/home/kjhan/miniconda3/bin/python -sB ../../tools/g451_l12_restart_status.py /gpfs/kjhan/RAR_QUMOND/runs "$temp_dir/slurm.psv"
```
