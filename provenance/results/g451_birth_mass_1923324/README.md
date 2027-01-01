# Stellar sampling in the two G451 zoom resolutions

The same efficiency per free-fall time does not imply the same minimum
gas mass for forming stars. In the [initialization routine](../../../patch/lagRamses/init_time.kjhan.f90#L455),
the mean gas mass associated with the finest initial grid scales as
eight to the power of minus the initial level. Each accepted draw
converts a multiple of 0.1 of this mass into one stellar particle.
The [sampler](../../../patch/lagRamses/star_formation.kjhan.f90#L1040)
limits the total removal to half the cell mass. With zero mass loading
at birth the cell needs at least twice one event mass.

The [measured L12 gas mass](../g451_birth_conditions_1860574/conditions.json)
gives an event mass of 459.72 solar masses and a minimum gas mass of
919.43 solar masses. For L13 the predicted values are 57.46 and 114.93
solar masses. Both use level 20 for stellar births. At a fixed redshift
the cell volume is the same, so the minimum hydrogen number density
from the half-cell cap is eight times higher in L12.

## Predicted thresholds

For initial level L the mass constraint corresponds to 0.2 times
8^(20−L) times the mean hydrogen density. We scaled the measured
mean at a = 0.016713407728917315 as a^−3. The three density columns
are in hydrogen nuclei per cubic centimetre. The code requires the
density to exceed the explicit cut and to reach the mass floor.
Cooling, refinement, the tracer mask and a random draw also matter.

| Redshift | Explicit cut | L12 mass floor | L13 mass floor |
|---:|---:|---:|---:|
| 39 | 2.464 | 41335 | 5167 |
| 29 | 1.039 | 17438 | 2180 |
| 9 | 1 | 645.86 | 80.73 |
| 4 | 1 | 80.73 | 10.09 |
| 2 | 1 | 17.44 | 2.18 |
| 1 | 1 | 5.17 | 0.646 |
| 0 | 1 | 0.646 | 0.081 |

At redshift 4, a level-20 cell at 20 per cubic centimetre could supply
a stellar event in L13 only. At redshift zero, the explicit cut exceeds
the two mass floors. Earlier sampling can still affect the stellar
populations and gas distribution at the present epoch.

## Measurement at birth

The [analysis](../../tools/g451_birth_mass.py) checks the gas densities
immediately before and after each accepted stellar birth against the
mass of the new particle. It counts particles separately from the number
of events, checks the stellar mass budget, and reports the fraction
of the birth mass drawn from cells that could not supply a single L12
event. This fraction is undefined if no particle formed. It describes
the whole volume within a single restart interval. It holds each donor
state fixed, so it cannot predict how a change of resolution would
alter its history or how many stars the other simulation would form.

The [replay](../../tools/g451_feedback_replay.py) includes this measurement
from [this revision](revision.txt) onward. Earlier submissions such as
[1923278](../g451_feedback_replay_1923278/) keep their original code.
The [19 synthetic tests](tests.txt) include a cell exactly at the limit
and another just below it.

[Grammar job 1923324](submitted.txt) checks four namelists and the
[small QUMOND box](../g451_feedback_age_1923192/). It applies a
hypothetical eightfold increase to the event mass on the same small
grid. Neither test executable gives an L13 zoom measurement here.
We checked the [resource request](preflight.json) and [upstream jobs](checked.psv).
The job reads existing data and does not change any production setting.

## Verification on 2 January 2027

Grammar [completed the job](measured/COMPLETE) at 04:50:58 KST with
exit code zero. We checked the [inputs](measured/inputs.sha256) and
[result digests](measured/artifacts.sha256). The [four sets of thresholds](measured/limits.json)
describe the production settings. The [birth records](measured/donors.json)
come from the small level-5 test box. In each of the three checks the
continuous and restarted calculations recorded 957 events in 32 new
stellar particles. All birth cells could supply at least one event
even at eight times the reference mass. These checks sample the same
test population. They leave the fraction below the L12 threshold in
the actual L13 zoom undetermined.

We preserved the [nine restart snapshots](../g451_q_transition_1919507/snapshots.sha256)
and rank logs for independent checks of the particle births.
