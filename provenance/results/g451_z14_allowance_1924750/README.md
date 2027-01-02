# G451 integration time and the step limit at redshift 14

The original ΛCDM zoom needs about 6.6 hours from the start of
[1923828](../g451_pair_update_1923299/forward/children.jsonl) to reach
redshift 29 at the recent rate. [QUMOND](../g451_z29_q_1913546/) already
reached that epoch. Beyond it, each new interval waits for both outputs.
We use the longer time for each interval and include the measured
startup and final processing allowance once per run.

| Target redshift | Cumulative integration hours | ΛCDM steps in the last interval | QUMOND steps in the last interval |
| ---: | ---: | ---: | ---: |
| 29 | 6.58–6.60 | 320 | Complete |
| 24 | 10.77–10.80 | 203 | 102 |
| 19 | 15.88–15.92 | 248 | 112 |
| 14 | 22.46–22.52 | 320 | 127 |
| 9 | 31.71–31.79 | 451 | 150 |

The two time estimates use four and twelve full updates. The counts
use twelve. The [calculation](../../tools/g451_chain_capacity.py)
extrapolates the increment in log scale factor for ΛCDM at redshift 39
and the supercomoving time increment for QUMOND at redshift 29.
The [scenarios](scenarios.json) omit queue and analysis delays. Further
refinement, gas collapse or stellar feedback can change both rates.
The table cannot date the onset of star formation or gas rotation.

## What could interrupt the sequence?

[Controller 1924292](../g451_z29_transfer_1924292/) uses revision
`2666abff7`. It allows 512 steps from redshift 14 to 9. That limit
requires a mean increment in log scale factor of at least 0.000792.
With 80 per cent of the measured increment, ΛCDM would need 563–564
steps. This is a sensitivity test. No existing measurement shows
that slowdown. In a separate test, doubling the cost per update
would exceed the current ten-hour allocation of 1923828.

[Revision a3391ce7f](revision.txt) allows up to 1,024 steps only for
the affected ΛCDM interval. It preserves the previous limit when
reading an older checkpoint. The target scale factor of 0.1, output
count, backup policy, physics, memory and wall-time checks stay fixed.
The [tests](unit.log) reproduce the original z29 and z24 estimates and
check both limits. The queued controller still uses its original code.
Check the measured step forecast before the restart at redshift 14.
A production change would require a verified replacement controller.

Grammar [1924750](job.txt) was [pending](queue.json) at registration.
Its [script](job.sbatch) checks both models through redshift zero with
synthetic checkpoint metadata and archived stellar tables. It checks
the executable identities without evolving the gas. The temporary
files go into an isolated test directory. The job requests one CPU,
2 GiB and 15 minutes. No production job or dependency changed.

## Separate initial resolution comparison

The [log sample](l12_controls.json) at 11:34 KST on 2 January places
1914121 at step 142 and 1914122 at step 147. At recent rates they
need about 2.05–2.07 hours and 0.70 hours of integration, respectively,
from those records to redshift 84.47. These two L12 controls use the
initial fields for the resolution comparison. That comparison also
requires the L13 outputs from jobs 1915476 and 1915477.

Check the records with `sha256sum --strict -c bundle.sha256` and run
`OPENBLAS_NUM_THREADS=1 /home/kjhan/miniconda3/bin/python -IsB verify.py`
from this directory at the recorded code revision.

## Restart checks on 2 January

[Grammar job 1924750](measured/accounting.psv) passed in 65 seconds.
Its [trial records](measured/staging.json) cover ten intervals per
model with synthetic populations, clocks and checkpoint headers.
The test rejected excess memory requests. It did not evolve the gas
or alter the active controller. The larger step allowance applies to
the tested ΛCDM interval from redshift 14 to 9 only.

For the next interval, we compared the two trial namelists with the
actual redshift 29 inputs from [ΛCDM](measured/l_policy.json) and
[QUMOND](measured/q_policy.json). The only changes are the restart
number, stopping step, scale factor and storage capacities for sinks
and QUMOND particles. Each trial requests one output at a = 0.04,
with both periodic intervals set to a billion steps. Both preserve
the cooling, UV background, metal enrichment and stellar and AGN
feedback settings. Dust and radiation transport remain off.
These comparisons check configuration only.

Run `python3 -IsB measured/audit.py` to repeat the comparison. Once
both production runs have staged their inputs, append the two redshift
24 job IDs in ΛCDM and QUMOND order. The [check](measured/audit.py)
then compares the actual inputs with their predecessors and derives
the expected step limits from the completed redshift 29 summaries.
The trial stopping steps use synthetic clocks and cannot serve as
production limits. The [isolated test](measured/test_audit.py)
accepts an example pair and rejects changes to cooling, backup
frequency, the stopping step and sink capacity.
