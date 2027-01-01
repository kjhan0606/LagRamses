# G451 continuation after an unsupported comparison

Grammar job 1919371 follows registrar 1919301. It supersedes the pending
job 1919321 and pins revision `12387145e0304fec0c032b2544f6b26340c1a195`.
Grammar assigned its minimum one-core priority to trial job 1919362,
which was cancelled before it ran. The replacement requests one CPU,
2 GiB and ten minutes for the receipt check. The submitted arguments,
script digest, dependencies and cancellation records are archived.
[Binding](binding.json), [before](before.tsv), [after](after.tsv),
[Slurm accounting](accounting.psv).

If a completed L12/L13 measurement finds no clean common acceleration
interval, the comparison job registers one planner for the next L13
output. That planner verifies the finished comparison and the original
pause before deciding whether the next pair can fit in memory,
wall time and storage. Its dependency also waits for the original
planner if that job is live. The simulation comparison governs restart
registration. The observer reports SPARC coverage separately.
The new code passed 103 tests. An isolated shell run checked that it
registers exactly one planner and preserves the measurement when the
scheduler rejects registration.

## First common output forecast

The [record](forecast.json) combines the current Slurm start estimates
with runtimes inferred from the first L13 steps and the corresponding
L12 interval. Times are in KST. Both production jobs were still pending
at 2027-01-01 18:30.

| Model | Job | Estimated start | Estimated runtime | Estimated output |
| --- | ---: | --- | ---: | --- |
| ΛCDM | 1915476 | 01-02 23:54 | 18.14 h | 01-03 18:02 |
| QUMOND | 1915477 | 01-03 00:26 | 23.41 h | 01-03 23:51 |

The first paired output is at redshift 84.47. The later forecast is
01-03 23:51 KST. Job 1916036 will refresh the estimate with
both production logs once the writers have run for at least 150
minutes. [Runtime evidence](../g451_l13_first_pair_1915476_1915477/README.md)
and [live timing](../g451_l13_live_watch_1916034_1916036/README.md).
