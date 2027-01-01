# G451 QUMOND executables across the first scheduled restart

Grammar job 1919507 ran seven integrations on four MPI ranks. The
[executables](executables.txt) match the first-output and restart
selections for G451. The L13 branch starts with the executable from
1914869 and reads its checkpoint with build 1916390 or the fallback
1915893. The L12 branch uses the same binary as 1914116 throughout.
Both labels refer to the intended zoom resolution. All tests used the
same [small gas box](../g451_live_epoch_check_1899696/), with initial
levels 3–5, a maximum level of 10, stellar efficiency 0.30, and a time
step cap of 0.05. The test switches off the secant guess and uses the
small box cloud width. It cannot date star formation in the zoom.

Each continuous run saved steps 4 and 8. We repeated the first four
steps, stopped at the scheduled output and restarted to step 8. Both
L13 readers shared the same stopped state. The [output schedule](policy.txt)
and [snapshot digests](snapshots.sha256) identify all nine files.

## What failed in the initial comparison

The [first checker](initial-error.txt) required identical SHA-256
digests of the final stellar records. The [L13 comparison](first-comparison.json)
gave the same ID, formation time, initial mass and final mass for each
star. Birth metallicities differed by at most 1.30 × 10⁻¹⁸. The digest
combines these five quantities. It agrees at step 4 and differs at
step 8. All eight blocks of the [earlier same-binary report](../g451_live_epoch_check_1899696/b.json)
agreed with their L13 counterparts, including the differences in
metallicity, gas, force and stellar motion.

The [second checker](../../tools/g451_q_transition.py) records the exact
digest test and checks each stored star's metallicity against its birth
record. It measures the metallicities of new stars separately. It also
requires the entire set of earlier comparison metrics to match for
each executable pair. This change applies only to the small test.
The production restart checks did not change.

## Current disposition

The seven integrations used revision `48bf4c7b1b0a5d235c425602b8b05195e3306cfe`.
Grammar [job 1919537](check.job) uses revision
`bb78eea0445093e6c91b0129a04012f75e804993` to read the nine outputs.
The last observation at 19:25 KST on 1 January 2027 found this job
waiting for priority. Keep its inputs until all three comparisons
have been inspected. The first comparison alone does not verify the
fallback or the L12 restart. No G451 production job changed.

The stage, input, parent and snapshot manifests refer to the original
run directory on Grammar. Verify the compact archive here with
`sha256sum -c local.sha256`.
