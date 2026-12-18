# Conditional recovery after the parent time limit

Grammar job 1756863 started on December 16. It was still running on
December 18 at 11:40 KST. Its main log showed a consistent baryon header
and the distributed level-nine FFTW solve. The largest reported refined
iteration count through the audit was six against the cap of 100.
The second checkpoint has 134217728 particles from 32 ranks. The
nominal 48-hour limit precedes the expected redshift-zero output.

Job 1773532 requests one third checkpoint on December 18 at 12:40 KST
if the original simulation is still running and the first two complete
dumps and expected signal history are present. This is a request only.
Check the actual HDF5 output and the COMPLETE marker before use.

The following jobs were registered at revision f7df8aae. Completion
must be checked separately. The new chain cannot use the older analysis
queue headed by 1756897, which expects the first dump to be at z = 0.

| Job | Trigger and output |
|---|---|
| 1773538 | Original terminal, 1773516 and 1773532 successful. Validate output 00003 on 24 ranks and compare one step to uninterrupted evolution. |
| 1773539 | After 1773538. Require the original to have timed out, revalidate the same checkpoint, and continue toward z = 0. |
| 1773540 | After 1773539. Read only the checked z = 0 endpoint for the halo catalogue. |
| 1773541 | After 1773540. Trace the initial cells. |
| 1773542 | After 1773540. Measure overlap with the coarse parent. |
| 1773543 | After 1773541 and 1773542. Check pairs at both centres. |
| 1773544 | After 1773541. Measure initial region sizes. |
| 1773545 | After 1773541. Check aperture sensitivity. |

The gate requests no new outputs. The continuation schedules a single
final file and at most one runtime checkpoint an hour before timeout,
approximately 25 to 35 GB each. If it times out, inspect the new 24-rank
checkpoint and validate a new rank configuration before another segment.
The 32-to-24 script cannot be reused for a 24-to-24 restore.
