# The G451 acceleration comparison in the zoom sequence

At a common Newtonian baryonic acceleration, the two simulations can
contribute rotation measurements from different radii. The comparison
uses adjacent accepted annuli and interpolates to the chosen acceleration
within each baryonic reconstruction. It reports each model's residual
from the empirical radial acceleration relation and the difference
between their residuals.

Two fixed-source QUMOND solves link the native gravity estimates. The
first uses the Lambda CDM realization's baryons and the second uses
the QUMOND realization's baryons. Within each model the force and
baryonic acceleration use the same reconstruction mesh. The sums of
the three gravity differences recover the difference between the
native fields. Both fixed-source solves use periodic cutouts and
zero imposed external acceleration. The end terms can therefore
include boundary and environment effects, and the first substitution
also removes the CDM contribution. The streaming and projection
terms then measure the changes from native gravity to gas rotation
and from gas rotation to a fitted sky velocity. Mesh and sightline
ranges quantify sensitivity to these choices.

Grammar job 1916188 waits for the first L13 outputs of the Lambda CDM
and QUMOND jobs 1915476 and 1915477. It uses the same revision for later
analysis when a pair supports a resolved rotation curve in the stellar
frame. Its two restart decks reserve at least 2,000 black hole sink
slots. The QUMOND capacity test used a checkpoint with two accreting
black holes and recovered identical state and feedback records.
[Capacity verification](../g451_sink_capacity_1916108/README.md).

Grammar job 1916190 waits for planners 1915742 and 1916188. It keeps
the verified L12 and L13 resolution comparison at redshift 71 bound
to the correct outputs. Both replacements completed the scheduler
preflight before their predecessors were cancelled. The first-output
reports follow the two primary runs. The deployment wrote analysis
scripts and scheduler records. [Job IDs and revisions](jobs.psv),
[dependency record](queue.after) and [accounting](registration-history.psv).

The regression tests ran on the deployed analysis and restart source.
The simulation comparison awaits paired native outputs.
[Regression tests](tests.txt).
