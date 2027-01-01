# Removal of completed RAR validation snapshots

On 1 January 2027, we removed 22 HDF5 snapshots that occupied
34,527,510,528 allocated bytes (32.16 GiB) in
`/gpfs/kjhan/RAR_QUMOND`.

| Tests | Jobs | Files |
| --- | --- | ---: |
| NGC 2403 fixed-source force and AMR checks | Syntax 448346–448349, 449502, 456155 | 12 |
| NGC 7793 fixed-source force check at 256³ | Syntax 449670 | 2 |
| Periodic FDM force convergence at 64³ and 128³ | Grammar 1765259 | 8 |

The NGC 2403 AMR source measurements were evaluated in jobs 448350
and 449512. The 512³ reference fields for both galaxies are still
available. Grammar job [1765264](../fdm_spatial_report_1765264/)
completed the FDM evaluation after correcting the earlier
postprocessor's check of the initial scale factor.

Before removal we matched file identities and sizes to the
27 December inventory and checked the active jobs on Grammar and
Syntax. After removal we verified all 22 paths were absent, checked
the identities of 19 G451 and 512³ reference snapshots, and checked
the hashes of 91 inputs, logs, headers, and measurement files.

The [deletion ledger](removed.tsv) records the paths and sizes.
Ten files have a previously recorded SHA-256 digest. The other
twelve were checked against their archived inode, size, and
modification time. The earlier analyses remain available.
Reprocessing the deleted three-dimensional fields requires
regenerating the corresponding test outputs.

The filesystem receipt is in
`/gpfs/kjhan/RAR_QUMOND/audits/rar_retired_static_raw_20270101_095046`.
