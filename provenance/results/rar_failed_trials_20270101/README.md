# Failed restart tests and duplicate G973 initial conditions

On 1 January 2027 at 21:04 KST, we removed [27 files](removed.tsv) from
the RAR project on Grammar. They occupied 11,432,394,752 allocated bytes
(10.65 GiB). This amount is additional to the [earlier inventory](../rar_storage_audit_20270101/).

Seven failed Hilbert restart tests had produced 19 HDF5 snapshots
(773,160,960 bytes). We kept the logs, configurations and available
diagnostics. The fifteen snapshots from successful tests 1763533,
1763618, 1763964, 1764124 and 1765577 remain available. Reconstructing
the failed snapshots themselves would require repeating the tests.

Jobs 1794488 and 1794489 failed during configuration after verifying
their working copies of the G973 white noise fields. We removed the
eight copies (10,659,233,792 bytes). The original fields from 1794390
and the copies used in [1794492](../g973_pair_q_1794492/) and
[1794493](../g973_pair_l_1794493/) remain available. The recorded
SHA-256 values agree across the source and both sets of runs. We
checked the file metadata against the December inventory and used
the existing checksums without rereading the large binaries.

We checked [job states](accounting.psv), [both queues](queues.json)
and the submitted RAR scripts before removal. No submitted job
referenced the failed runs. The [verification](verified.json) covers
all 27 removed paths, 27 comparison files, five G451 checkpoints
and the [G451 input list](../rar_storage_audit_20270101/g451_inputs.py).
The [plan](plan.json) records file identities. Grammar holds the
original ledger and scripts in
`/gpfs/kjhan/RAR_QUMOND/audits/rar_failed_trials_FtU7Y5vA`.
