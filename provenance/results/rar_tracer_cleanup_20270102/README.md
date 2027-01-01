# RAR storage on 2 January 2027

At 00:12 KST we released 15,386,776,576 bytes (14.33 GiB) on Grammar.
Together with the [1 January receipts](../rar_peak_fdm_cleanup_20270101/),
this brings the net reduction in file allocations to 598,848,220,160
bytes (557.72 GiB). This accounting includes the cost of the new links.
We left all simulation snapshots and Slurm jobs unchanged.

## G434 refinement tracers

We compared the [full SHA-256 digests](hashes.json) of the five initial
level tracers in [job 1763967](../qumond_g434_sources_1763967/) with
those of 75 copies in 15 runs. Each digest matched both the file for
the same level and the original input manifest. We made the [five
originals](protected.json) read-only and replaced the [copies](replaced.tsv)
with relative links. Keep these originals with the runs. Make private
copies before modifying the tracer fields. We checked every link after
replacement. Job 1765640 failed but other runs use its step 279 output.
That checkpoint remains available.

## G1059 initial conditions

We deleted the [level 10 white noise cache](removed.tsv) from cancelled
job 1756774. The [phase measurements](../g1059_phase_1756836/) used
levels 8 and 9. Those files, the MUSIC settings, logs and the completed
[lower resolution run](../g1059_ic_1756821/) remain available.
Recreating the discarded field requires running the generator again.

We checked [job histories](accounting.psv), [both queues](queues.json)
and 79 RAR batch scripts. The [checks after cleanup](verified.json)
covered 832 protected paths, five G451 checkpoints and 209 initial
condition files. Of the 482 files in the G451 manifests, 324 passed
digest checks and 158 passed metadata checks. The [file identities](plan.json)
and the scripts are archived on Grammar in
`/gpfs/kjhan/RAR_QUMOND/audits/rar_tracer_3aO0RCiy`.
