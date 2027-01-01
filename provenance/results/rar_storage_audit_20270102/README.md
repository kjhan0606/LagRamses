# RAR storage on Grammar, 1–2 January 2027

As of 04:53 KST, the [34 ledgers](verification.json) account for a net
reduction of **700,797,036,544 allocated bytes (652.67 GiB)** in
`/gpfs/kjhan/RAR_QUMOND`. This total includes the [earlier receipts](../rar_storage_audit_20270101/)
and the [two exploratory DMO outputs](../rar_dmo_tests_20270102/).
It deducts the cost of new links and excludes any savings from deleting
old links. Other users and jobs also change the free space on GPFS.

We checked 1,013 distinct paths. The 134 removed files, including 105 HDF5
files, and nine removed links were absent. The 870 links that replaced
duplicate copies resolved to 455 distinct nonempty originals. Keep those
originals in place. Some discarded test snapshots would require a new
run to study quantities beyond the archived measurements.

No changed path overlapped the 832 protected G451 paths. We confirmed
that five checkpoints and 209 initial condition files had nonzero sizes.
The [G451 check](../rar_storage_audit_20270101/g451_inputs.py) also read
52 manifests and verified 324 files by digest and 158 by metadata.
The nine QUMOND restart test snapshots remain available for replication.

Run `python -IsB reconcile.py` on Grammar to repeat the read-only
[check](reconcile.py). It visits only named paths. This reconciliation
did not remove additional data or change the queue.
