# G451 uniform-grid test files

On 1 January 2027 we removed the two archived copies of the four gas
fields written by Grammar tests 1918856 and 1918871. Each field matched
the SHA-256 digest of its counterpart in the unfiltered run of 1918871.
Both local phase files matched the original level-eight file in the
production realization 1912083. We removed these two copies and their
four symbolic links. The ten regular files occupied 805,470,208 bytes
on GPFS.

The [ledger](removed.tsv) identifies each surviving file. We checked
the active [queues and RAR batch scripts](queues.json) on Grammar and
Syntax before deletion. All 27 [protected records](plan.json) passed
the [post-deletion check](verified.json), including both the full and
filtered fields from 1918871. They remain available for comparison with
the [pre-conversion measurement](../g451_long_wave_control_1918915/).
No restart, production initial condition or hydro snapshot was removed.
