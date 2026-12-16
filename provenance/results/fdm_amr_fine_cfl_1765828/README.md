# Synchronous parent step shortened by the child CFL

Grammar 1765828 used the same binary as the [synchronous AMR clock gate](../fdm_amr_sync_1765787/),
with an explicit wave drift and a smaller wave Courant factor in the
all-wave test. The run completed four steps with 4096 L7 octs and no
snapshots or backups. Its original postprocessor required consecutive
accepted intervals to vary, which is unsuitable for this fixed fine
Nyquist limit. The revised reproduction distinguishes the variable
interval test from the test of a stricter child limit. The stored
[dispatch records](dispatch.txt) were reanalyzed without rerunning the
simulation.

At step zero the parent selected 0.0555623 code-time units. The child
limited the step to 0.0345840. Both gas and FDM used that accepted step
on both levels, and parent-first dispatch occurred once per level.
The child shortened all four parent proposals. The [clock audit](clock_reaudit.json)
finds zero FDM–gas mismatches and zero zero-duration FDM advances.
This all-wave test used no AMR subcycling and does not check mixed
interface transport.
