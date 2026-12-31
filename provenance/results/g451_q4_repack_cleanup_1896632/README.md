# Removal of the temporary G451 QUMOND rank-layout copy

On 1 January 2027 we removed the HDF5 file produced by [Grammar job
1896632](../g451_migrate_1896632/). The job reordered the original
step-621 QUMOND snapshot from 16 to 64 MPI ranks. The [permutation
comparison](../g451_q4_check_1897338/) and [native restart
test](../g451_q4_check_1897349/) had both finished. The native reader
rebuilds the domains from the original snapshot.

The file occupied 10,865,672,192 allocated bytes (10.12 GiB). The
[receipt](receipt.json) records the archived checksum, completed jobs,
and active Grammar jobs checked before removal. It also records the
surviving step-621 snapshots from both models and the QUMOND output
at redshift 39. The header, effective input, logs and measured
comparisons are available. Repeating the older offline permutation
test requires a new copy from the original step-621 snapshot.

We verified that the file was absent and checked the [five earlier
removals](../g451_raw_cleanup_1913050/removed.tsv) again. The
filesystem receipt is in
<code>/gpfs/kjhan/RAR_QUMOND/audits/g451_q4_repack_cleanup_1896632</code>.
