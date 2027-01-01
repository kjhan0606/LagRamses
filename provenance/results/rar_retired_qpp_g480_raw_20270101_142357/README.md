# Removal of RAR trial snapshots

On 1 January 2027 we removed two HDF5 snapshots that occupied
14,287,585,280 bytes (13.31 GiB) in /gpfs/kjhan/RAR_QUMOND.

- Grammar job 1793734 reached its scheduled output in the 100 cMpc/h
  QUMOND parent box. The audit rejected the fixed-leaf check in 72 of
  161 records, and the paired comparison was cancelled. The earlier
  verified redshift-84 checkpoint and the measured update history
  remain available. [Update history](../zoom_clock_overlap_1805141/)
- Grammar job 1760906 failed the first Group 480 restart comparison.
  The restart census and energy table remain available. The
  tighter-tolerance checkpoint used by the subsequent particle-ID
  and solver diagnostics remains available. An archived symbolic
  link in the first run's restart directory still records the removed
  source path. [First comparison](../g480_checkpoint_1760906/)
  · [Particle-ID follow-up](../g480_id_pair_1761061/)

The [deletion ledger](removed.tsv) gives the precise paths and byte
counts. We matched both files to the December inventory and found
zero references in the active Grammar and Syntax queues and the
submitted RAR scripts. The earlier Group 480 digest is recorded in
its snapshot manifest. The QUMOND trial was checked against its
archived inode, size and modification time. The [post-removal
verification](verified.json) confirms both paths are absent. It also
checks the identities of 14 reference files and the hashes of 15
saved diagnostics and inputs. The reference files include the G451
checkpoints and the initial-condition completion record.

The filesystem receipt and the deletion script are in
/gpfs/kjhan/RAR_QUMOND/audits/rar_retired_qpp_g480_raw_20270101_CWDLvqZk.
