# RAR test data cleanup on 2 January 2027

At 02:43 KST we released 22,406,427,648 allocated bytes (20.87 GiB)
on Grammar. The total accounts for the allocation of each new link.
It excludes earlier cleanups and changes in free space from other jobs.

## Duplicate initial fields

We compared [SHA-256 digests](hashes.json) for the files listed in the
[replacement ledger](replaced.tsv). We replaced 110 G434 field copies
and 149 QUMOND level-8 test copies with relative links to [45 read-only
originals](protected.json) in runs 1751770, 1752802 and 1756322.
All 259 links resolve to their intended files. The distinct level-7
refinement mask in the wide test from job 1756061 remains separate.
Keep the originals available. Copy the fields into a new directory
before modifying them.

## DDO 154

We removed the [2.54 Myr snapshot](removed.tsv) from the LLF stability
test in job 1768415. The [gas positivity and force checks](../ddo154_live_llf_gate_1768415/verified.json),
inputs, log and header remain available. Measuring additional fields
at that time would require rerunning the test. We verified both 20 Myr
snapshots from array 1768536 against their recorded digests and checked
the [rotation measurements](../ddo154_live_pair_1772613/) from job 1772613.

## Checks

We checked the [job histories](accounting.psv), the [Grammar and Syntax
queues](queues.json) and 88 RAR batch scripts. The [verification](verified.json)
covered the same 832 G451 paths before and after cleanup. The five
checkpoints and 209 initial condition files passed metadata checks.
Of the 482 files in the G451 manifests, 324 passed digest checks and
158 passed metadata checks. No Slurm jobs changed. The original file
identities, scripts and effective plan are on Grammar in
`/gpfs/kjhan/RAR_QUMOND/audits/rar_test_copies_RozqbG8m`.
