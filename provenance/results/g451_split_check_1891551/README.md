# G451 continuation checks

Grammar job 1891551 completed in four seconds with exit code zero on
2026-12-30 KST. All eight checks passed at revision
`d8bbe415eb1001d5c7ee7e03cfc12e45ba9ad32f`. No integrator ran and no
snapshot or backup was written.

The tests used the archived input decks with example step numbers and
placeholder file sizes. They checked the default direct route and the
optional QUMOND stop at redshift 34. Both routes end at redshift 29.
The direct output is 00006. QUMOND produces 00007 if the extra stop is
used. The two analyses share the preceding redshift 39 mass table.
Synthetic manifests tested the two paths and rejection of a missing
link or an altered checkpoint manifest. Separate tests used the archived
solver benchmark and a small native scheduled restart from job 1804858.
The restored rms force matched the saved value at the reported precision.

These checks do not demonstrate numerical equivalence of two evolved
G451 histories. Use the direct route by default. Wait for the paired
redshift 39 analysis, runtime and memory checks and a fresh storage
estimate before any new production submission. An extra stop requires
a full additional dump and a separate check before restarting.

The small files here can be verified with `sha256sum -c artifacts.sha256`.
The input manifest also references staged source files and the cluster
archive.
