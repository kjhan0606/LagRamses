# G451 time to matched outputs after redshift 84.47

The first common report estimates the time to redshifts 48.98 and
39 using the most recent four and twelve complete updates. These
extrapolations were accurate to within 3 per cent for ΛCDM on the
earlier L12 mesh. For QUMOND the measured time to redshift 48.98 was
1.88–1.89 times the estimate. At that epoch the mesh changed on
every update in the [last interval](../g451_z49_rehearsal_1919917/).

| L12 model | First report to z = 48.98, hours | Recorded hours over the three subsequent allocations |
| --- | ---: | ---: |
| ΛCDM | 34.62–34.87 | 35.44 |
| QUMOND | 21.41–21.50 | 40.44 |

The [archived report](../g451_l13_report_replay_1914634/report.json)
and [Slurm times](jobs.psv) use whole allocations, including startup
and output. The two models must reach the same expansion factor before
the next pair can begin. For example, ΛCDM took longer on the first
leg and QUMOND took longer on the next two. Concurrent starts and no
queue waits would therefore give 43.88 h to the common L12 output.
The maximum of the two total model times would miss 3.44 h.

## Conditional estimate for the L13 pair

For each model, we multiply the three measured L12 durations by the
ratio of its L13 and L12 first allocation times. We sum the longer
duration of each matched leg to estimate the elapsed time for the
pair. This calculation assumes that relative costs across epochs
repeat at the higher resolution. The [pilot calculation](pilot.json)
uses the planned 18.14 and 23.41 h for the first L13 allocations.
These runs had yet to start when we made this estimate.

| Target redshift | ΛCDM hours | QUMOND hours | Paired hours |
| --- | ---: | ---: | ---: |
| 71.08 | 18.6 | 23.9 | 23.9 |
| 58.83 | 39.2 | 70.9 | 70.9 |
| 48.98 | 58.9 | 125.0 | 125.0 |
| 39 | 83.3 | 185.6 | 185.6 |

All durations start at the first common output. These redshifts
divide the historical costs for estimation. The live restart planner
can choose other intermediate outputs to stay within 46 hours per
allocation. The [separate replay](../g451_z49_rehearsal_1919917/revised.json)
included four shorter segments from redshift 71 to 49. It agreed
with this estimate within 4 per cent for each model. Both estimates
draw on the same L12 timings.

At redshift 39 the historical QUMOND run changed from 16 to 64 ranks.
The earlier ΛCDM output failed its internal energy check. We therefore
extend the cost per unit of integration clock from redshift 58.83–48.98
through the final interval. We use logarithmic expansion for ΛCDM
and supercomoving time for QUMOND. The switch to LLF transport, mesh
growth, stellar birth, placement and extra restarts can change the
cost. These estimates omit queue and analysis delays and do not
predict when a rotating galaxy will form.

## Reproduction

Run from this directory. The second invocation accepts a verified
first-output status file for writers 1915476 and 1915477. It keeps
the direct short-window forecasts alongside the historical scenario.

```sh
sha256sum --strict -c inputs.sha256
py=/home/kjhan/miniconda3/bin/python
"$py" -sB ../../tools/g451_time_outlook.py --pilot | cmp - pilot.json
"$py" -sB ../../tools/g451_time_outlook.py --status /path/to/l13-common-status.json
```
