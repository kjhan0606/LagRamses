# G451 epoch selection for the paired radial acceleration relation

The G451 workflow advances past an epoch when the two models lack
a usable comparison at common baryonic acceleration. The native
stellar-frame rotation and particle-resolution checks still identify
candidate epochs. For those epochs, the projection fits gas rotation
and finds the acceleration intervals supported by both models and all
three source reconstructions. A matched comparison needs resolved
projected rotation at a common inclination in at least one of those
intervals. Finite beam widths measure sensitivity to angular resolution.

From redshift 39, the next planner waits for the paired analysis and,
when registered, its projection. It advances one epoch when valid
measurements give no shared acceleration interval or no common
inclination. It records a usable epoch once a projected comparison
satisfies the existing ring criteria. If the sequence reaches
redshift zero, the final analysis records the available measurements
and ends the evolution. A failed projection registration is recorded
in the scheduler log and does not determine the physical outcome.

Grammar job 1916254 waits for the first L13 outputs 1915476 and
1915477. Job 1916256 waits for the L12 planner 1915742 and the L13
planner 1916254 to register the separate redshift-71 resolution
measurement. The new registrations use the tested analysis revision.
[Job IDs](jobs.psv) and [scheduler accounting](accounting.psv).

The unit tests exercise common acceleration and projection with
different baryonic profiles. The scheduler fixture ran the production
scripts against a mock scheduler and synthetic checkpoints. It covered
unresolved rotation, disjoint acceleration ranges, different usable
inclinations, a successful match, a rejected projection registration,
and the present epoch. G451 physics results require the native
simulations. [Regression tests](tests.txt) and [scheduler fixture](scheduler-fixture.json).
