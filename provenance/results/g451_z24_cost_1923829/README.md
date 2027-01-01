# Time and memory for the next G451 pair

At 08:55 KST on 2 January 2027 QUMOND job 1913546 had reached
step 917 at redshift 31.19. The ΛCDM writer 1923828 had no assigned
start time. Job 1923829 depends on both writers and has not submitted
the next integrations. The [estimates](projection.json) start at
redshift 29 and end at redshift 24. They exclude waiting for either
writer and all Slurm and analysis delays.

| Model | Timing sample | Updates | Time with four updates (h) | Time with twelve updates (h) | Peak per rank (GiB) | Requested per rank in the controller (GiB) |
| --- | --- | ---: | ---: | ---: | ---: | ---: |
| ΛCDM | Last complete interval before the z = 39 output | 203 | 4.19 | 4.20 | 2.38 | 10 |
| QUMOND | Running integration through step 917 | 102 | 3.89 | 4.08 | 2.89 | 6 |

For QUMOND the [current peak](usage.psv) was 2.36 GiB. The table uses
the larger peak from the previous integration. At 1.25 times either
model's measured peak the memory fits the proposed allocation.
Using the previous output sizes gives about 25.96 GiB for one output
per model at a = 0.04 and no backups. The measured available space
exceeded twice the estimated size plus 8 GiB. The clock estimates
fit the 512-step and 46-hour limits. Both provisional requests round
to seven hours with the controller's factor of 1.5. Neither request
is an allocation. Costs can change as the gas refines.

The [monitor](../../tools/g451_continuation_cost.py) uses the
[registered plan](../g451_pair_update_1923299/forward/plan.json)
for previous overheads, memory and pending rates. After a writer
finishes, the monitor requires a verified receipt. It excludes the
possibly shortened final step and any updates after the scheduled
output. The controller will repeat the checks on the actual outputs.
The [queue](queue.psv) and [accounting](accounting.psv) identify the
jobs and their dependencies at the time of the sample.

To refresh, collect the two accounting rows and their job steps on
Grammar. Supply sstat records only for running integrations. Keep
the header alone if neither job is running. Run the monitor from
provenance/tools with a fresh directory for the two input tables.

```bash
sacct -P -j 1913546,1923828 -o JobIDRaw,JobName%42,State,ElapsedRaw,NTasks,AllocCPUS,TimelimitRaw,MaxRSS,ExitCode > "$dir/accounting.psv"
active=$(awk -F'|' '$1 ~ /^(1913546|1923828)$/ && $3=="RUNNING" {print $1}' "$dir/accounting.psv" | paste -sd, -)
if test -n "$active"; then
    sstat -a -P -j "$active" -o JobID,NTasks,MaxRSS,MaxRSSTask,MaxRSSNode,AveCPU > "$dir/usage.psv"
else
    echo 'JobID|NTasks|MaxRSS|MaxRSSTask|MaxRSSNode|AveCPU' > "$dir/usage.psv"
fi
PYTHONPATH=../../tests OPENBLAS_NUM_THREADS=1 /home/kjhan/miniconda3/bin/python -sB g451_continuation_cost.py /gpfs/kjhan/RAR_QUMOND/runs "$dir"
```
