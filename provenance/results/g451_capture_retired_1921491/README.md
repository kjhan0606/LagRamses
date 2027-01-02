# G451 capture test outputs on 2 January 2027

At 11:15 KST we removed [four HDF5 files](removed.tsv) from the small
QUMOND capture test on Grammar. They occupied 183,025,664 allocated bytes.
Job 1921491 failed its restart comparison. The [header audit](../g451_capture_audit_1924416/)
and [particle comparison](../g451_capture_rows_1924429/) established why
it failed. The [corrected test](../g451_capture_grid_1924450/measured/)
passed. All four jobs had ended. We checked the [queues](queues.json)
on Grammar and Syntax and matched each file to its original SHA-256 digest.

This removal supersedes the [earlier availability record](../g451_capture_cleanup_1924450/).
Reproducing the original discrepancy from the fields requires rerunning
the test. The inputs, shared checkpoint, executable, logs, capture records,
headers and comparisons remain available. The working audit directory is
`/gpfs/kjhan/RAR_QUMOND/audits/rar_capture_1921491_WgkrChJ2`.

The [42 ledgers](verification.json) account for 657.459 GiB of released
allocation across the project, including [earlier savings](../g451_qdirect_cleanup_1924549/).
The same 832 protected paths passed the checks before and after removal.
The checks include the sizes of the production snapshots at redshift 39
and the QUMOND checkpoint at redshift 29. We did not rehash those large
files. On Grammar, run `sha256sum --strict -c bundle.sha256` here and
then `/home/kjhan/miniconda3/bin/python -IsB verify.py`.
