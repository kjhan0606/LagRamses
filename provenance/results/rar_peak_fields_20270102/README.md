# Duplicate initial fields in the L13 and L14 tests

On 2 January 2027 at 01:14 KST we released 11,785,168,896 allocated
bytes (10.98 GiB) on Grammar. Including the [earlier receipts](../rar_tracer_cleanup_20270102/),
the reduction in allocations amounts to 610,633,389,056 bytes (568.70 GiB).
The amounts include the cost of the replacement links.

We compared [full SHA-256 digests](hashes.json) of 295 input fields
with their run manifests. The [198 duplicate copies](replaced.tsv)
now point to [97 read-only originals](protected.json) in four test runs.
Keep those originals with the runs. Make private copies before writing
to any of these fields. The trial that failed during regridding
(1768859) shares its initial fields with the successful 1772622 test.
We preserved its logs and all snapshots.

We checked the [jobs](accounting.psv), [both queues and 86 RAR batch scripts](queues.json)
before replacing files. We verified all new links and checked that the
same [832 protected paths](verified.json) remained available. The five
G451 checkpoints and 209 initial condition files passed metadata checks.
The G451 manifest check verified 324 digests and checked 158 other files
by metadata. The scripts and file identities are archived on Grammar in
`/gpfs/kjhan/RAR_QUMOND/audits/rar_peak_fields_SeH4Yrj8`.
