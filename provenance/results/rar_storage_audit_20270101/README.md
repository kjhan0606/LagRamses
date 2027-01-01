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

## G451 startup and restart inputs at 20:21 KST

The [input check](g451_inputs.py) follows 41 named manifests used by
the four first-output jobs (1914121, 1914122, 1915476 and 1915477),
the resolution comparison (1915730) and the two restart planners
(1919454 and 1919460). The check found all 427 distinct referenced
files. It verified the digests of 279 files, including the simulation
executables and files up to 1 MiB. It checked the presence of the
other 148 files. The production scripts check the full input digests
on the compute nodes. The L12 and L13 inputs shared the required fields
at levels 8 through 12 and used separate refinement masks at level 12.

To protect the named inputs during later cleanup, run the commands below
from this directory on Grammar. The list includes the manifest paths,
the paths they name and the resolved targets. These gave 729 unique
paths during this check. The list covers the specified inputs only.
Check active jobs, newer runs and their restart outputs separately.

```sh
report=$(mktemp -d)
/home/kjhan/miniconda3/bin/python -IsB g451_inputs.py --paths "$report/paths"
```

## Inputs for the queued validation jobs

The input check also follows the nine restart test snapshots and their
rank logs for job 1919627, the original CAMB tables and executable for
job 1919683, and the archived circle geometry for job 1919689. The
extended check on Grammar found all 482 referenced files across 52
manifests. It verified 324 digests and confirmed the presence of 158
larger inputs. The generated list contains 832 named paths and resolved
targets, including all nine test snapshots and the CAMB binary. The
validation jobs verify their full inputs when they run.

## Reconciliation at 21:27 KST

The [failed restart tests and duplicate G973 inputs](../rar_failed_trials_20270101/removed.tsv)
account for another 11,432,394,752 bytes. Across all 20 receipts, the net
reduction in allocated space was **433,206,626,304 bytes (403.46 GiB)**.
This includes the 30 replacements counted above. We checked all 163 paths
for duplicates. All 124 deleted files (96 HDF5) and nine deleted links
were absent. The 30 replacement links resolved to the expected originals
with the recorded sizes.

We confirmed that none of the deleted paths appeared in the list of 832
protected paths. All five G451 checkpoints and 209 initial condition files
were present with nonzero sizes. The 52 manifests still referenced 482
distinct files. We verified 324 digests and checked the other 158 files
by metadata only.
