# Periodic gravity for nearly uniform gas and growth from numerical perturbations

The earlier exact-uniform fix passed a single step. In Grammar
1776116 the moving Newtonian control with a step of 0.01 failed
in the first gravity solve after transport. The initial gravity
solve had zero residual and no iterations.

In ffecb536 we subtract the global minimum density before computing
the weighted mean. The periodic source is invariant under this
constant shift. This avoids summing the large uniform background
when the contrast is tiny and preserves density differences between
ranks. The existing projection and solver tolerances still apply.

All three jobs used the same isolated Group 434 binary with this
source change. Job 1776130 repeated the nine single-step tests.
Job 1776131 ran the twelve one- and four-rank tests. Both gravity
laws gave zero initial force for global uniformity and a nonzero
force when each rank had a different constant density. Job 1776132
ran ten single-rank evolutions over 0.64 supercomoving time units
from a = 0.02 to approximately 0.020408. Gas mass stayed within
1e-12 of its starting value. No snapshots or backups were saved.

## Final volume-weighted RMS gas density contrast

| Gas at the start | Gravity | 32 steps | 64 steps |
|---|---|---:|---:|
| Uniform, at rest | Newtonian | 0 | untested |
| Uniform, at rest | QUMOND | 0 | untested |
| Uniform, 8 km/s bulk motion | Newtonian | 2.473e-15 | 3.560e-15 |
| Uniform, 8 km/s bulk motion | QUMOND | 3.850e-9 | 4.295e-9 |
| Cosine amplitude 1e-8, 8 km/s | Newtonian | 6.909e-9 | 6.909e-9 |
| Cosine amplitude 1e-8, 8 km/s | QUMOND | 4.670e-8 | 4.671e-8 |

Uniform gas in bulk motion should remain homogeneous. Its first
QUMOND step at dt = 0.02 has an RMS contrast of 7.73e-17. The
subsequent growth gives 8.24% and 9.20% of the respective final
perturbed QUMOND RMS values. Halving the step does not remove it.
The ratios compare separate nonlinear histories. They are neither
a correction to subtract nor a bound on the Group 434 zoom.
The next control should vary spatial resolution and mesh geometry
at fixed physical volume and separate uniform motion from a real
perturbation. Full time histories are in g434_drift_1776132/history.csv.
