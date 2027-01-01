# When can both G451 runs reach redshift 29?

At 03:00:53 KST on 2 January 2027, ΛCDM job 1913267 had finished 41 updates since the restart. It had reached redshift 47.171. QUMOND job 1910324 had already reached redshift 39. The [queue](latest.psv) placed the independent QUMOND advance 1913546 at 07:18. That estimate can change. Controller 1922309 still needed the ΛCDM checkpoint. No ΛCDM writer for redshift 29 had been submitted.

The [estimate](outlook.json) uses the latest four and twelve updates in the running ΛCDM log and the [verified QUMOND timings](../g451_z39_q_diagnosis_1913386/q_z29_budget.json) before the shortened final step. The two sequences can run concurrently from redshift 39 to 29. We therefore take the later of their projected endpoints. We use the first ΛCDM update to estimate its restart cost. We include the earlier startup and output costs for QUMOND. We cannot yet measure the cost of writing the ΛCDM checkpoint on this layout.

| Updates used | ΛCDM reaches 39 | ΛCDM hours from 39 to 29 | QUMOND hours from 39 to 29 | Both at 29 with no extra delay | Both at 29 with one hour of extra ΛCDM delay |
| --- | --- | --- | --- | --- | --- |
| 4 | 07:29 | 6.93 | 7.10 | 14:25 | 15:25 |
| 12 | 07:21 | 6.73 | 7.17 | 14:28 | 15:05 |

These clock times are conditional scenarios in KST. Extra ΛCDM delay includes output, validation, the paired analysis and the queue for the next allocation. The first scenario assumes all four take zero additional time. Neither scenario includes the final paired analysis at redshift 29. No start time is guaranteed. The [controller](../../tools/g451_forward.py) recomputes the actual request after validation.

## Effect of refinement on the allocation

The [replay](replay.py) measures advance per update in log scale factor for ΛCDM and supercomoving time for QUMOND. It uses each contiguous window of four or twelve full updates after startup to estimate the cost of the same future interval. All 66 ΛCDM windows and 298 QUMOND windows fit the respective step and time budgets. These windows overlap. Their spread is a sensitivity test, with no statistical confidence level.

| Interval | Estimated updates | Longest time from sampled rates | Time available or assumed |
| --- | ---: | ---: | ---: |
| ΛCDM from step 813 to 39 | 207 | 4.52 h | 9.11 h remaining |
| ΛCDM from 39 to 29 | 320 | 7.00 h | 11 h projected |
| QUMOND from 39 to 29 | 180 | 7.35 h | 11 h allocated on start |

If refinement increases both the update count and the wall time per update by 25 per cent, the twelve-step estimate for QUMOND rises to 11.18 h. This is a hypothetical stress test. The observed rates give no reason to delay the pending QUMOND job by changing its allocation. Check the live rate against the remaining time when the writer starts. In particular, at 225 updates the job can afford about 175 s per update after the estimated fixed costs. The current twelve-step reference was 142.52 s.

The running ΛCDM job used a [sampled peak](live_rss.psv) of 2,026,184 KiB per MPI task at the check. The short [restart trial](../g451_llf32_restart_1913181/slurm.psv) reported a higher maximum of 6,968,364 KiB. Neither reading bounds future memory use. The request is 10 GiB per rank. This timing check did not submit or modify any job.

Run the commands below in this directory on Grammar to replay the recorded log prefixes.

```bash
set -eo pipefail
sha256sum -c bundle.sha256
/home/kjhan/miniconda3/bin/python -IsB replay.py | cmp - outlook.json
```
