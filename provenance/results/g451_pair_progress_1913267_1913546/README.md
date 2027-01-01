# G451 timing through the next two paired restarts

At 05:40 KST on 2 January 2027 the original ΛCDM run had reached
redshift 42.006 and QUMOND had reached 36.244. The [live sample](live.json)
contains 167 and 47 completed updates respectively. Neither run had
formed stars at its latest reported mesh. The [QUMOND snapshot at
redshift 39](../g451_z39_validation_1910324/) already exists.

The [projection](forecast.json) uses the last four or twelve complete
updates of each model. ΛCDM advances in log scale factor for this timing
estimate. QUMOND uses the supercomoving interval with matter density
parameter 0.0493017. The next ΛCDM integration starts after the
redshift 39 comparison. The two restarts from redshift 29 share a
starting time set by the slower arrival. The [queue](queue.psv)
shows the dependency of controller 1923299 on the ΛCDM job.

| Updates | Delay per restart | ΛCDM at 39 | QUMOND at 29 | Both at 29 | Both at 24 |
| --- | --- | --- | --- | --- | --- |
| 4 | None | 07:24 | 10:02 | 14:12 | 18:31 |
| 12 | None | 07:25 | 10:12 | 14:16 | 18:36 |
| 4 | 1 h | 07:24 | 10:02 | 15:12 | 20:31 |
| 12 | 1 h | 07:25 | 10:12 | 15:16 | 20:36 |

Times use KST and the later end of each clock bracket. The bracket
accounts for differences between the solver clock and the allocation
clock. Delay stands for output, validation, queue and restart costs
between integrations. The projections stop when the solver reaches the
target. They assume unchanged rates and omit verification of that final
output. New mesh levels, changes in time step and the onset of star
formation could change these times substantially.

The three future integrations require approximately 320, 203 and 102
updates (ΛCDM to 29, ΛCDM to 24 and QUMOND to 24). Each fits under
the 512-step and 46-hour ceilings at these rates. Each actual request
still depends on the completed parent timings and memory measurements.
No job was submitted by this estimate.

```sh
set -eo pipefail
sha256sum -c artifacts.sha256
/home/kjhan/miniconda3/bin/python -sB ../../tools/g451_pair_progress.py live.json | cmp - forecast.json
```
