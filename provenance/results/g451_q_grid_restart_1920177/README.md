# G451 QUMOND grid capacity test on Grammar

Job 1920177 restarted a small test box with 37,568 grid slots per rank.
The [reference run](../g451_q_transition_1919507/) used 30,016.
At step eight, the [particle census and field comparison](comparison.json)
gave matching counts and a maximum scaled difference of 5.35 × 10⁻¹⁶.
The test measures sensitivity to allocated storage in a four-rank
restart. The stars and sinks belong to the test box.

## Storage on 2 January 2027

The run directory is
`/gpfs/kjhan/RAR_QUMOND/runs/g451_q_grid_restart_QJkF5Lu4`.
After checking the job, logs, inputs and output digests, we removed
[one HDF5 file](removed.tsv) occupying 44,630,016 allocated bytes.
The queue at 08:07 KST showed no reference to the job or run directory
in job names, dependencies, working directories or commands. The file
was outside the [832 protected paths](protected.json). Both original
[reference files](reference.sha256) passed a fresh digest check after
removal. The run directory still holds the effective inputs, rank logs,
output metadata and comparison. Reproducing unmeasured fields requires
rerunning the test.

The [combined audit](verification.json) adds this file to the
[previous 34 ledgers](../rar_storage_audit_20270102/). The net decrease
in allocated file blocks totals 700,841,666,560 bytes (652.71 GiB).
The total excludes the six files awaiting [independent
verification](../g451_original_capacity_1923418/). On Grammar, run
`sha256sum --strict -c bundle.sha256` in this directory to verify the
archive and `python3 -IsB verify.py` to check the 35 ledgers against
the working files. The original snapshot manifest records the removed
file's digest.
