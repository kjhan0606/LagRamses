# Spatial footprint of the QUMOND zoom tracer

Grammar analysis 1763983 compares the small cosmological adaptive box
with gas mass cuts from job 1763618 against the same calculation with
the advected level tracer from job 1763964. Both runs use identical
effective namelists and compare checkpoints at the same step and scale
factor. The original oct centres come from the four rank-local initial
leaf exports of job 1763434. The analysis checks exact oct and parent
nesting in both HDF5 hierarchies.

| Checkpoint step | Level | Original octs | Original octs retained with gas mass | Original octs retained with tracer | Total octs with gas mass | Total octs with tracer |
| --- | --- | --- | --- | --- | --- | --- |
| 4 | 4 | 64 | 57 | 64 | 57 | 64 |
| 4 | 5 | 8 | 4 | 8 | 7 | 11 |
| 8 | 4 | 64 | 57 | 64 | 57 | 64 |
| 8 | 5 | 8 | 4 | 8 | 9 | 13 |

The tracer preserves all original level 4 and level 5 octs in the small
test. The level 5 footprint also grows by three octs at step 4 and five
at step 8. The overlap measures retained grid coordinates over the
simulated interval. Longer runs can move the tagged gas relative to
the initial coordinates. The counts do not measure how much tagged gas
stays at high resolution after such motion.

The analysis read existing checkpoints and created no new snapshots.
