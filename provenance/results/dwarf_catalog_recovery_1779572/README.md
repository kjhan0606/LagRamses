# Dwarf catalogue recovery and snapshot manifest paths

The submitted original catalogue job 1774171 expects an absolute final
snapshot path in the parent's artifact manifest. The parent runner
records the final snapshot path separately as absolute but passes a
relative path to `sha256sum` when it writes `artifacts.sha256`. If the
parent succeeds with that format, the existing catalogue script will
reject the otherwise recorded snapshot before it verifies the manifest.
The currently submitted job cannot be changed by editing its source.

The updated catalogue verifies an exact snapshot entry whether the
manifest path is relative or absolute, checks the full manifest and
requires a complete, non-symlinked final snapshot. It accepts the
original 1774170 continuation or the explicitly recorded 1779513
continuation, with separate ancestry checks. The screen accepts the
new dynamically assigned catalogue, trace, pair, region and aperture
job IDs. It continues to require the same pinned revision for all five.

Grammar 1779561 completed with exit code zero. It checked relative and
absolute entries, duplicate and partial paths, a missing completion
marker, an outside path and a symlink, and it verified the manifest
entry of the already completed QUMOND snapshot 1778870. The test checks
path selection; the catalogue separately verifies actual file hashes
and the final epoch. No parent simulation or galaxy catalogue was run.

Grammar 1779572 waits for the conditional parent continuation 1779513,
the path test 1779561 and termination of the original catalogue
1774171. If the original catalogue completed and its hashes pass, the
router submits nothing. If the original parent succeeds and the old
catalogue fails with the diagnosed path mismatch, the router uses the
original verified parent. If the original parent times out and the
verified continuation reaches z=0, the router uses the continuation
only after the old catalogue is automatically cancelled. User-cancelled
or other ambiguous cases are not automatically resubmitted. The router
submits the existing catalogue, trace, overlap, pair, region, aperture
and final screening jobs with explicit dependencies, records each new
job ID and uses a durable lock against repeated submission. These jobs
read existing output and do not produce simulation snapshots. They do
not by themselves demonstrate a formed hydrodynamic galaxy or the RAR.

The router and all downstream tasks omit exclusive and node-count
requests. They use revision 25cb42fb09e93f32ef5d8b5d5b8ba9714999bb8a.
A partial submission is marked as failed with the submitted IDs kept
for manual repair. Submission is not a completed catalogue.

Superseded. After testing the actual submission graph, the agent found
that a failed `sbatch` inside command substitution needed an explicit
error check. The agent submitted the corrected router 1779601 first,
confirmed that 1779572 had no dependent jobs, and cancelled only 1779572.
The original parent, original catalogue and continuation were not
cancelled. See [the corrected routing record](../dwarf_catalog_recovery_1779601/).
