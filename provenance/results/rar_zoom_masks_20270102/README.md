# Duplicate refinement masks in 19 completed zoom tests

On 2 January 2027 at 02:14 KST we released 12,849,542,144 allocated
bytes (11.97 GiB) on Grammar. Including the [previous receipts](../rar_zoom_noise_20270102/),
the net reduction amounts to 652,230,230,016 bytes (607.44 GiB).
Both totals deduct the space used by replacement links.

The [ledger](replaced.tsv) lists 63 copies for G434, G470, G480, G973
and G1059 and 84 copies for the peak tests. In each case the tracer
file `ic_pvar_00001` and the refinement mask `ic_refmap` in the same
initial grid directory had identical [SHA-256 digests](hashes.json).
We checked all 294 files against the original run manifests. We made
each [mask](protected.json) read-only and replaced the duplicate
tracer with a relative link to the mask. Keep each pair together.
For a new run that writes either field, first make two independent
copies in a separate run directory.

All [19 jobs](accounting.psv) finished successfully. We checked
[both queues and 88 RAR scripts](queues.json). One script retrieves
Python source for 1594575 from Git. No submitted script referred to
the selected data. We changed no jobs or snapshots.

We verified all 147 links and compared [G451 inputs](verified.json)
before and after replacement. The same 832 protected paths passed.
Five checkpoints and 209 initial condition files passed the metadata
checks. Of the 482 files listed in the G451 manifests, 324 passed
digest checks and 158 passed metadata checks. The scripts and original
file identities are in `/gpfs/kjhan/RAR_QUMOND/audits/rar_masks_ads6gLLe`.
