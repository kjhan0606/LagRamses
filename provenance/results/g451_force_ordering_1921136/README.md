# How much of the G451 rotation difference comes from the force calculation?

The two galaxies can reach the same Newtonian baryonic acceleration at
different radii. At each such acceleration the projected contrast is
P = log10(g_rot,Q / g_rot,L). The [comparison](../../tools/g451_joint_rar.py)
uses the same declining radial segments as the [pressure analysis](../g451_pressure_1920148/).
The empirical reference cancels from this difference. Only intervals
with matched stellar centres, common projected inclinations and no
coarse CDM particles enclosed at the outer endpoint qualify.

We evaluate two forces in the same periodic ΛCDM cutout. Both use
the same gas, stars and sinks. One solves the Newtonian equation with
CDM. The other solves QUMOND without CDM and with zero imposed external
acceleration. The logarithm of their ratio, QUMOND over Newtonian, is
F. A third solve gives the Newtonian force of the baryons alone. It
separates the effect of removing the halo from that of changing the
field equation. The matching acceleration uses gas and stars alone.

The [new test](../../tools/g451_force_ordering.py) asks where P keeps
its sign and where P − F has the same or opposite sign. The remainder
includes changes in the baryon distribution, boundary fields, gas
motions and projection. A reversal identifies a term large enough to
reverse the ordering in this decomposition. It cannot establish what
rotation would develop if the same initial galaxy evolved under a
different gravity law.

## Reading joint.json

Each eligible interval now contains `force_ordering`. The three
quantities under `open_intervals_gbar_m_s2` cover a common ordering,
persistence after subtraction and reversal after subtraction. Each
reported pair gives the limits of an open interval. A null result
means that the required strict signs do not hold together on any
resolved interval. A missing force measurement, coarse contamination
or no common inclination yields a separate status.

We keep the ΛCDM source grid fixed between P and F on each track.
We vary the two models' position angles and grids independently.
Every track is affine in log10(g_bar) on the selected segment. We
intersect its sign constraints with all others across both initial
resolutions and all common inclinations. This includes crossings
between sample points. The 10⁻¹² dex tolerance handles numerical
ties. It has no statistical interpretation. The endpoint medians
refer to individual pairs of sightlines on the fine mesh. The
interval test uses all pairs.

## Verification and deployment

The [tests](../../tools/test_g451_joint_rar.py) include a positive
interval missed at both endpoints and the midpoint, a correlated
mesh shift, and disagreements between resolutions or viewing angles.
Two [small HDF5 tests](reader.txt) exercise the force and pressure
measurements on synthetic data. The [analysis suite](suite.txt)
ran 99 tests. The [isolated batch check](staged.txt) ran 31 tests
from the staged observer and checked the scripts for the next
restart. These tests do not measure a G451 galaxy.

[Grammar job 1921136](binding.json) supersedes the unstarted analysis
job 1920148. It waits for 1919927 and uses the same resources. The
[scheduler check](preflight.json) covers the registration job only.
The [before](before.psv) and [after](after.psv) records show unchanged
dependencies for all eight upstream jobs. The [accounting](accounting.psv)
records the cancellation before execution. No extra simulation or
snapshot is required. The sign test leaves the restart decisions
unchanged.
