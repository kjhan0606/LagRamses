# RAR simulation storage on 1 January 2027

The [17 receipts](ledgers.tsv) account for 94 regular files, including 74 HDF5 files, and nine symbolic links in the RAR working area on GPFS. The files occupied 404,046,561,280 allocated bytes (376.30 GiB). We counted each path once and excluded link sizes. This total measures the files removed during the day. Other projects and jobs also change the free space on GPFS.

The [last removal](removed.tsv) freed 201,342,976 allocated bytes. Job 1756883 made a second copy of the HOP particle positions for 16,777,216 particles. We verified that its SHA-256 digest matched [the original from job 1271118](plan.json) and that both conversions describe the same input snapshot. The [catalogue](../dwarf_catalog_1756883/) and its grouping manifest do not require the extra copy. The [queue checks](queues.json) found no reference to the copy. After removing it, we rechecked the original digest, the catalogue products, the particle ID map and the group assignments.

We [checked](verification.json) all 103 removed paths and confirmed that the 14 named replacement files still exist. For G451 we verified the presence and nonzero sizes of the five listed checkpoints and 209 initial condition files for the two resolutions. This check reads file metadata and existing manifests. It does not rehash the multi-gigabyte simulation outputs. The tally excludes earlier dates and small synthetic test streams.

To repeat the read-only checks on Grammar, run the following commands in this directory. The report goes to a new temporary directory.

```sh
report=$(mktemp -d)
/home/kjhan/miniconda3/bin/python -IsB verify.py "$report"
cmp ledgers.tsv "$report/ledgers.tsv"
```

## Reconciliation at 20:08 KST

The 17 receipts above and two later ledgers cover 136 distinct paths.
Together they account for **421,774,231,552 bytes (392.81 GiB)** of
released storage. The table counts each regular file once and deducts
the space occupied by the 30 replacement links.

| Ledger | Change | Released bytes |
| --- | --- | ---: |
| [First 17 receipts](ledgers.tsv) | Removed 94 files and 9 links | 404,046,561,280 |
| [G451 compact mask](../g451_compact_duplicates_1802602/replaced.tsv) | Linked 30 duplicate inputs to their originals | 2,826,012,672 |
| [Time step tests](../rar_timestep_cleanup_20270101_1914/removed.tsv) | Removed 3 snapshots | 14,901,657,600 |

We reran the check above and recovered the original ledger byte for byte.
All 106 deleted paths were absent. Each of the 30 replacement links
resolved to its recorded original with the expected size. The five
G451 checkpoints and 209 initial condition files passed the metadata
checks. The [nine restart test snapshots](../g451_q_transition_1919507/snapshots.sha256)
were present and excluded from this total because [job 1919627](../g451_q_transition_check_1919627/)
still needed them.
