# Time from the first paired G451 output to redshift 39

The [previous estimate](../g451_first_time_outlook/) extends the cost per
unit of integration time at redshifts 58.83–48.98 to the next interval.
Both calculations change to a local Lax–Friedrichs flux with a slope
limiter at redshift 48.98. We used the available LLF measurements to
estimate how much the remaining time depends on that extrapolation.

The [pilot estimates](pilot.json) use the planned first allocation times
of 18.14 h for ΛCDM and 23.41 h for QUMOND. The durations below start
at the first common output at redshift 84.47. They include the wait for
the slower model on each leg and exclude queue time, analysis delays
and the cost of any extra restarts. Neither simulation had started.

| Target and assumption | ΛCDM (h) | QUMOND (h) | Pair (h) |
| --- | ---: | ---: | ---: |
| 48.98, earlier L12 history | 58.9 | 125.0 | 125.0 |
| 39, extrapolate the preceding interval | 83.3 | 185.6 | 185.6 |
| 39, LLF with measured MPI speed ratios | 84.7 | 194.2 | 194.2 |
| 39, LLF with linear MPI scaling | 91.5 | 203.6 | 203.6 |

The L12 integrations changed from 8 to 32 MPI ranks in ΛCDM and from
16 to 64 in QUMOND. To put the last leg on the same basis as the
previous legs we multiply its elapsed time by the estimated speedup
before applying the first-epoch L13 to L12 ratio. Stronger assumed
speedup therefore implies a longer inferred time on the original
layout. The scenarios do not give confidence limits.

The [ΛCDM restart](../g451_llf32_restart_1913181/) supplies two steps.
At their mean advance in log scale factor the interval takes 248 steps.
We use the second step at 71.19 s and a speedup of 3.17. This estimate
omits startup and output. A completed and verified LLF32 run 1913267
with matching Slurm accounting replaces this estimate when available.

The [QUMOND LLF job](../g451_z39_q_diagnosis_1913386/) took 22,855 s.
Only the [shared prefix](../g451_recovery_overlap_1910320/) of two
HLLC runs gives a measured speed ratio across these layouts. We use
3.53 from the completed updates preceding their failure. The calculation
uses no physical measurements from the failed runs. The difference of
8.6 h from the previous paired forecast combines the transport, mesh,
placement and scaling assumptions. It cannot isolate a cost of LLF.

## Registration and checks

[Grammar job 1921718](binding.txt) follows 1918572. It reads the
checksummed status and requires two successful writers and a successful
report. An unverified pair gets no measured forecast. The first report
can schedule a retry. If that happens, rerun the tool on the verified
retry status. The small analysis job requests one CPU and 1 GiB for
five minutes. It leaves all production dependencies unchanged and
writes no simulation outputs. The scheduler assigns its lowest priority
to a single CPU. The [submission test](preflight.txt) refers to a
different identifier than the actual job.

The [ten tests](tests.txt) passed with the isolated inputs and the
spooled script matched the [pinned revision](revision.txt). The
[tool](../../tools/g451_llf_outlook.py) accepts `--pilot` or
`--status /path/to/l13-common-status.json` and optionally
`--completed-lcdm RUN ACCOUNTING`. Its scheduled result is
`/gpfs/kjhan/RAR_QUMOND/analysis/g451_llf_outlook_1921718/outlook.json`.
