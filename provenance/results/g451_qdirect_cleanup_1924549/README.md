# G451 restart data and RAR storage on 2 January 2027

At 10:49 KST the [41 records](verification.json) accounted for
705,757,945,856 bytes (657.288 GiB) of released allocation in
`/gpfs/kjhan/RAR_QUMOND`. The [previous total](../g451_capture_cleanup_1924450/)
already included the first 40 records. The [latest removal](../g451_qdirect_capture_1924549/removed.tsv)
accounted for 552,173,568 bytes from 12 temporary HDF5 outputs of
jobs 1924511, 1924531 and 1924549. The [comparison](../g451_qdirect_capture_1924549/)
preserves both failures and the successful test. Additional measurements
from those fields require rerunning the small tests.

Across the 1,080 distinct paths, 199 regular files and nine links were
absent. Of the files, 136 were HDF5 snapshots or test data. Another 872
duplicate copies had been replaced with links to 456 originals. The
total deducts the storage used by the replacement links. Other work also
changes the free space on GPFS. This reconciliation removed no further files.

All 12 input directories from the three tests point to a single shared
checkpoint from [job 1919507](../g451_q_transition_1919507/). Its digest
matched the record. Keep this file in place. We also checked all 832
protected G451 paths, including the earlier manifests, and found no
missing files. The checks covered 209 initial condition files and the
sizes of both snapshots at redshift 39. For [QUMOND at redshift 29](../g451_z29_q_1913546/),
we checked the size of the HDF5 file, the manifest and the digests of
the header and completion marker. We did not rehash the large snapshots.

On Grammar, run `sha256sum --strict -c bundle.sha256` here, followed by
`/home/kjhan/miniconda3/bin/python -IsB verify.py`. The [check](verify.py)
reads only the named records and files.
