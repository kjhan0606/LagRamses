# RAR test output cleanup

On 1 January 2027, ten HDF5 files from finished Grammar validation runs were removed from `/gpfs/kjhan/RAR_QUMOND/runs`. Together they occupied 3,708,223,488 allocated bytes (3.454 GiB).

| Validation | Run IDs | Recorded evaluation |
| --- | --- | --- |
| DMO restart capacity | 1269531 | The run reached the requested epoch. The velocity threshold failed after it wrote `comparison.json`. Jobs 1269534, 1269536, 1269546 and 1270048 completed the follow-up comparisons. |
| Synthetic QUMOND sources | 1269845, 1269846 | Jobs 1269851 and 1269858 archived the field comparison, source receipts and first-boundary diagnostic. |
| G434 output at the first scale-factor crossing | 1765654 | The [endpoint measurement](../g434_aout_smoke_1765654/endpoint.json) verifies that the test saved its output after the first crossing. |
| Fixed-patch FDM seed-phase controls | 1766319, 1766357 | Jobs 1766333, 1766341, 1766350 and 1766358 completed the follow-up analyses. Job 1766357 also saved its phase comparison. |

The [deletion ledger](removed.tsv) records the exact paths, byte counts and SHA-256 digests from the original or downstream analysis manifests. Active Grammar job arguments, dependencies and RAR scripts were checked against the run names and IDs. Each listed HDF5 file was confirmed absent. The continuous DMO reference, G434 restart input, and G451 checkpoints and writer fixtures were verified after removal. Effective inputs, logs and compact results are available in the run and analysis directories.
