# First validated G451 L13 step and common output

The QUMOND integration 1914869 ran for 26 minutes and 41 seconds on
Grammar and passed the first-step checks. RAMSES logged 318.09
seconds of startup and 1222.93 seconds for the coarse update.
The maximum relative solver residual was \(9.34\times10^{-10}\).
The 265,024,383 AMR leaves contained no dark matter, and the
total baryon mass was unchanged at the recorded precision.
The first step had zero stars and sinks and produced no snapshots
or backups. Its [native summary](qumond-first.json) records these
checks.

The [controller plan](plan.json) schedules a common output at
\(a=0.011699877790578905\), or \(z\simeq84.47\). The estimates use
the first-step timings and the corresponding measured L12 interval.
Job 1915476 is the 32-rank ΛCDM branch and job 1915477 is the 64-rank
QUMOND branch. Their estimated execution times are 18.14 and 23.41
hours, and the requests are 28 and 36 hours. Each branch writes one
native HDF5 snapshot and zero backups. The estimated paired file
size is 140.77 GiB. The allocation check found 44,285,340,680,192
available bytes and required 310,889,709,954 bytes.

At 06:30 KST on 1 January 2027, both simulation jobs were awaiting
allocation. Slurm then forecast 08:02 KST on 2 January for both
starts. Given those allocations and the measured first-step
estimates, the QUMOND output would set the common completion
around 07:26 KST on 3 January. The earliest actual start and the
rates of the longer integrations will update this forecast.

The first common output is used by the gas and stellar report
1915482 and by the continuation planner 1915479. The resolution
comparison 1915481 also waits for the L12 controls. The production
snapshot jobs and these analyses are listed in the
[Slurm record](slurm.psv).
