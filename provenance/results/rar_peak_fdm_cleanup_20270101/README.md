# RAR test data removed on 1 January 2027 at 23:37–23:39 KST

We released 30,276,417,536 allocated bytes (28.20 GiB) on Grammar.
This brings the total across the [previous receipts](../rar_phase_archive_20270101/)
and these two checks to 583,461,443,584 bytes (543.39 GiB).
These totals account for the space used by replacement links. They
measure file allocations on GPFS, where other jobs also change free space.

## Duplicate initial random fields

The [ledger](phase/replaced.tsv) lists 34 copies of MUSIC white noise
fields in tests 1775518, 1775743, 1781057 and 1790373. Relative links now
point to [20 shared originals](phase/protected.json). Keep the originals
read-only and copy them to a private directory for any future write.
The net saving was 28,656,760,832 bytes. We checked the original SHA-256
records against the archived manifests and matched the file identities
to the December inventory. Nine 16 KiB samples matched in each pair.
We did not recompute the full file digests. The [verification](phase/verified.json)
covers every link and its destination. We excluded runs 1768731 and
1772684 because queued jobs referred to those directories.

## Completed FDM numerical controls

We removed [three HDF5 files](fdm/removed.tsv) that occupied 1,619,656,704
bytes. Job [1766447](../fdm_hjm_timestep_1766447/) tested half the time step.
Job [1766516_2](../fdm_hjm_seed_sampling_1766516/) tested density and
phase reconstruction together. Both tests used a fixed refined patch.
We checked the completed jobs, archived measurements, input settings,
original digest records and file metadata before deletion. The original
logs and compact results remain available. Further measurements of
the removed fields would require repeating the tests. The four snapshots
from 1766416_2 and 1766516_1 passed the [metadata check](fdm/verified.json).

We checked both Slurm queues and the submitted RAR scripts
[before replacing the duplicate files](phase/queues.json) and
[before deleting the snapshots](fdm/queues.json). We verified the
same 832 protected paths before and after each change, including checks
on five G451 checkpoints and 209 initial condition files. The G451
manifest check verified 324 digests and checked 158 files by metadata.
The scripts and receipts are in the following directories on Grammar.

- /gpfs/kjhan/RAR_QUMOND/audits/rar_peak_noise_NeiS4FEN
- /gpfs/kjhan/RAR_QUMOND/audits/rar_fdm_trials_UVcluLgE
