# G451 restart after the first common high-resolution output

The next allocation depends on the slower branch and on the memory
required by each MPI rank. The [rehearsal](rehearse.py) uses the script
and modules pinned by [Grammar planner 1919917](../g451_sink_population_1919917/replacements.psv).
On 1 January 2027 its stored script had SHA-256
`f0c8e64a1fc23e87e2cbd3593366f829c2385079dcf609fff224dcf906ae1828`
and Slurm required both 1915476 and 1915477 to succeed. We copied the
modules listed by the script into an empty directory. Its ten restart
unit tests passed. This check did not submit a job.

## Anticipated resource use

We combined the [L13 first-interval estimates](../g451_l13_first_pair_1915476_1915477/plan.json)
with the [L12 MPI times](l12.psv) and the two
[launch namelists](../g451_l13_launch_replay_1915476_1915477/). The
planner multiplies each estimated first duration by the ratio of the
second L12 duration to the first. We rounded the first duration up to a
whole second. We used the measured pilot rank memory and assumed that
no QUMOND star or black hole had formed. The [result](rehearsal.json)
forecasts a single leg from redshift 84.47 to 71.08. Both namelists
specify a = 0.01387312356273937 and the original hydro and feedback
settings. Each saves one snapshot and zero backups.

| Model | L12 MPI ratio in seconds | L13 steps | Estimated hours | Requested hours | Max first-interval RSS per rank |
| --- | --- | ---: | ---: | ---: | ---: |
| ΛCDM | 40207 / 39264 | 190 | 18.57 | 28 | 20,958,771 KiB |
| QUMOND | 27832 / 27228 | 160 | 23.93 | 36 | 19,923,302 KiB |

These RSS thresholds include a 25 per cent margin and the new workspace
for sinks and particles. In both tests the planner accepted the listed
limit and stopped one KiB above it. The new pair would occupy about
140.77 GiB. The planner required more than 310,889,709,954 free bytes
(289.54 GiB) and stopped at equality. At the check GPFS had
42,034,761,039,872 free bytes. The real planner will read the current
free space, both HDF5 headers and the completed MPI accounting.

## A slower first interval

If the first QUMOND integration takes more than about 30 hours of
MPI runtime, the initial ratio estimate alone
would require more than the 46 hours allowed for the next job. The
planner then checks the rate over the latest four and twelve coarse
updates. To exercise this path, we supplied synthetic logs with equal
increments in scale factor and a QUMOND duration of 35 hours. The
timing reader selected a common intermediate output at a = 0.01334958
(redshift 73.91). We passed the resulting policies and namelists to
the continuation planner with a second synthetic log for each model.
Both restarts used output 2 and reached the planned scale factor for
output 3 in the forecast. The two requests were 25 and 46 hours for
the first leg and 8 and 15 hours for the second. The exercise tests the scheduler logic. The actual runtimes and
galaxy properties remain unmeasured.

Run the following on Grammar in this directory to check the archived
result. The test uses the named reference summaries and capacity file
on GPFS, substitutes a checkpoint occupancy and a free-space value,
and uses tiny marker files for the timing reader. It never launches
RAMSES or invokes Slurm. The native restart still requires a valid
checkpoint and an independent comparison of the state at the restart.

```sh
work=$(mktemp -d)
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 \
  /home/kjhan/miniconda3/bin/python -IsB rehearse.py "$work/test"
cmp rehearsal.json "$work/test/rehearsal.json"
```
