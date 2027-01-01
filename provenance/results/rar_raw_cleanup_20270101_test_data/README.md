# RAR raw test data cleanup

On 1 January 2027 we removed 17 regular files from completed or failed
tests in the RAR GPFS workspace. They occupied 8,759,459,840 allocated
bytes (8.16 GiB). We also removed five symbolic links to the retired
white-noise files.

Grammar job 1802464 regenerated the G451 zoom initial conditions at
single precision. Its five white-noise caches were only used to generate
the test fields. The fields, seeds, generator and compact comparison are
still available, as is the production double-precision realization. The
[trace comparison](../g451_trace_precision_12_1802479/) reads the saved
fields directly. The [cache ledger](caches/removed.tsv) also records four
intermediate files from the failed dwarf catalogue job 1796456. The
original snapshot, particle ID map, group membership and catalogue
outputs are available for later analysis.

Grammar job 1273979 left eight snapshots from an initial BIMOND restart
test. The successful rerun 1273980 used the same executable. The
[comparison](bimond/comparison.json) found identical arrays in all 63
datasets of each file pair and matching stored attributes. The checked
replacement files remain available. The [snapshot ledger](bimond/removed.tsv)
records the digests of both versions.

The Grammar and Syntax queue checks found no active references to the
deleted files. After deletion we checked the eight replacement files
against their expected digests and verified the identities of 116
protected files. Those files include the original dwarf snapshot, the
G451 production initial-condition records and the verified G451
checkpoints. The [cache verification](caches/verified.json) and
[snapshot verification](bimond/verified.json) record the checks.
