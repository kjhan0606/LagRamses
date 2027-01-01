# Shared MUSIC white noise fields for G434, G480 and G973

On 1 January 2027 we replaced 26 redundant copies of the initial random
fields with relative symbolic links. The [ledger](replaced.tsv) accounts
for 119,978,399,744 allocated bytes (111.74 GiB) after subtracting the
links. Together with the [earlier 20 receipts](../rar_storage_audit_20270101/),
the net reduction was 553,185,026,048 bytes (515.19 GiB). These are file
allocations. Other activity can affect the free space reported by GPFS.

| Group | Jobs whose copies were replaced | Job holding the shared files | Links |
| --- | --- | --- | ---: |
| G434 | 1596136 | 1746560 | 5 |
| G480 L12 | 1758504 | 1763079 | 5 |
| G480 L11 | 1762772, 1762901 | 1758457 | 8 |
| G973 | 1794492, 1794493 | 1794390 | 8 |

Keep the [18 shared files](protected.json) with their dependent runs. We
made eight of them read-only. The other ten already had this protection.
Use a private copy in a new directory if a generator needs write access.
For G480 L11, [audit 1762966](../g480_reaudit_1762966/) and
[audit 1762967](../g480_reaudit_1762967/) verified the fields after the
original jobs failed their log checks. We checked both audit paths again.
All model-specific density and velocity fields and all snapshots remain
in place.

We matched the archived SHA-256 records, checked the file identities
against the December inventory and compared nine 16 KiB samples per
file. We did not recompute full hashes of the large binaries. The
[plan](plan.json) stores the original metadata and sample digests.
The [queue check](queues.json) found no references to these jobs in
the Grammar and Syntax queues or in the submitted RAR scripts.
After replacement we checked all link destinations and repeated the
sample comparisons. The [verification](verified.json) covers the same
832 protected G451 paths before and after cleanup, five checkpoints
and 209 initial condition files. The working records and the scripts
are in `/gpfs/kjhan/RAR_QUMOND/audits/rar_phase_archive_mX92ZLw1`.
