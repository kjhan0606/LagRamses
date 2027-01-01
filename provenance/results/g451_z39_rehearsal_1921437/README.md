# Scheduling G451 from redshift 49 through the switch to LLF

We exercised the restart code used by [Grammar job 1921437](../g451_z49_regrid_budget_1921437/registration.psv).
Both scenarios in [the replay](schedule.json) reach z = 39 in three paired
allocations. The controller uses the same scale factor for both models at
every restart. Each job fits its own time and step limits. We therefore
left the queued controller and both initial integrations intact.

| MPI speed assumption | Output | Redshift | ΛCDM hours / request | QUMOND hours / request |
| --- | ---: | ---: | ---: | ---: |
| Measured ratio | 7 | 43.925 | 12.43 / 19 | 34.42 / 46 |
| Measured ratio | 8 | 39.666 | 11.70 / 18 | 30.80 / 46 |
| Measured ratio | 9 | 39.000 | 2.00 / 4 | 5.59 / 9 |
| Linear scaling | 7 | 43.925 | 15.67 / 19 | 39.06 / 46 |
| Linear scaling | 8 | 40.168 | 12.91 / 20 | 31.04 / 46 |
| Linear scaling | 9 | 39.000 | 4.36 / 7 | 10.26 / 16 |

From the first common output at z = 84.47, the two scenarios both give
127.74 hours to z = 48.98. The LLF legs add 70.81 or 80.35 hours, giving
198.56 or 208.10 hours to z = 39 before queue delays. We sum the longer
MPI time in each pair. These values include the extra restart legs absent
from the earlier continuous forecast.

Each leg writes one checkpoint per model with no periodic output or backup.
Under the assumed occupancies the three new pairs would total about 422.3 GiB.
The scheduler chooses the actual number of outputs and the scale factors
from the verified parent states, measured rates, memory and free space.

## Evidence and limitations

The [replay](replay_llf.py) loads the exact modules from the planner
revision and reproduces all four legs of the [earlier replay](../g451_z49_rehearsal_1919917/revised.json).
It then checks the change from HLLC to LLF with slope type 9 in both
namelists, follows each partial output through the restart history,
and checks that the final scale factor is 0.025.

The [QUMOND log](../g451_z39_q_diagnosis_1913386/) supplies all 158
updates in the L12 interval on 64 ranks. Its MPI step took 22,816 seconds
within a 22,855-second allocation. The replay includes the 26.97 seconds
of MPI time after the final update. The [ΛCDM test](../g451_llf32_restart_1913181/)
provides only two steps on 32 ranks. We extrapolate the logarithmic
advance in scale factor and use 71.19 seconds for subsequent updates,
with 81.20 seconds for the first. ΛCDM output overhead is unknown.
Each new leg pays the first-step cost again. A step cut by an output
boundary can contribute a full step to both adjacent legs.

We apply the L13 to L12 MPI time ratio at z = 71 after accounting for
the change in the L12 rank count. The [two scaling assumptions](../g451_llf_outlook_1921718/)
use either measured speed ratios (3.17 and 3.53) or linear scaling (4).
The QUMOND speed ratio comes from the shared HLLC updates before failure.
Only timings from that overlap enter the estimate. The larger assumed
speedup implies a higher inferred cost on the original MPI layout.
These scenarios give no confidence limits.

If the stellar rotation review calls for continued evolution at z = 39,
the planner can restart both models from output 9. The final QUMOND leg
in the first scenario has just 12 updates. The entire leg supplies the
rate because the timing reader needs 14 updates to form its recent windows.
The other scenario has 20 updates. Both plans advance toward z = 29 with a
first checkpoint near z = 35.44. The test verifies supply of 2,000 sink
slots per model and 67,108,864 QUMOND particle slots. Capacities do not
indicate actual particle counts.

This scheduling test uses temporary marker files, ample free space,
pilot memory estimates and zero new particles. It does not launch the
hydrodynamics solver, submit a job or verify native restart physics.
Wall times assume simultaneous starts in each pair and omit Slurm waits,
analysis delays and extra file transfers. The L13 measurements must
replace the pilot estimates once the writers finish.

On Grammar, run the following in this directory with the archived
timing files available.

```sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 \
  /home/kjhan/miniconda3/bin/python -IsB replay_llf.py | cmp - schedule.json
sha256sum --check artifacts.sha256
```
