# Three G451 QUMOND restart comparisons

Grammar job 1919627 reads the [nine small test snapshots](../g451_q_transition_1919507/snapshots.sha256)
from job 1919507. The three workers compare the continuous integration
with a restart at coarse step four. The L13 and fallback comparisons
share the same initial output and continuous solution. The L12 run
uses its own control. Each process opens its own HDF5 files and writes
a separate comparison. Publication of the summary requires all three
workers to succeed. No worker evolves the gas or writes a new snapshot.

The [original job](old.psv) had no downstream dependency in the
[queue check](before.psv) and was cancelled with zero elapsed time.
The two stored scripts matched the versions at
`bb78eea0445093e6c91b0129a04012f75e804993` and
[`af3eafb58`](pin.txt), respectively. We verified the syntax trees of
both measurement functions against the original checker. The [new
allocation](preflight.json) provides one CPU per comparison and 6 GiB
in total for up to five minutes. The G451 zoom integrations use
separate allocations.

The [registration record](status.json) shows the verification waiting
for priority on 1 January 2027. The comparisons remain open until the
per-branch results and final summary have been checked. Preserve the
inputs while the verification depends on them.
