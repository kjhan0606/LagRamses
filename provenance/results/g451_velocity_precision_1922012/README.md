# How much velocity error can erase a difference in the G451 RAR?

A common sign for the acceleration difference can persist even when a
small change in a fitted rotation speed would reverse it. We now measure
how much the speeds would have to change to produce a tie. We also
measure the radial change in the contrast. A constant velocity
calibration for each disc cancels from this second comparison.

## Fixed baryonic acceleration

The [joint analysis](../../tools/g451_joint_rar.py) uses the same
declining branches, stellar centres and particle checks as the
[beam comparison](../g451_beam_ordering_1921545/). Each pairing keeps
one inclination, beam and resolution and independently varies the two
azimuths and baryonic force grids. The projected radii can differ.
For each pairing we form the difference

    D = log10(g_rot,Q) − log10(g_rot,L),    g_rot = V²/R.

At fixed baryonic acceleration the empirical reference cancels. Denote
the largest allowed fractional speed error by f. With the radii and
baryonic mass model held fixed, the largest reduction of a signed
difference is

    B(f) = 2 log10[(1 + f)/(1 − f)].

For a positive gap d in dex the first possible tie occurs at
f = tanh(d ln(10)/4). The [calculation](../../tools/g451_force_ordering.py)
uses both signs of D. Each projected track is affine in log baryonic
acceleration. The minimum across tracks is concave. Its maximum gives
the strongest separation shared by all sampled configurations, which
can fall between the endpoints. The minimum over the whole interval
occurs at an endpoint. The [tests](../../tools/test_g451_joint_rar.py)
compare the maximum with all pairwise intersections for 40 sets of
synthetic lines.

In each eligible interval of joint.json, beam_ordering contains
matched_velocity_precision. The field best gives a location and
the minimum gap at that location. The field whole_interval_limit
applies to the full closed interval. A null value means no common
strict ordering there. A missing sightline restricts the result to
matched directions. Check full_direct_coverage before describing it
as valid for every accepted direct sightline.

## Radial change

For each track we subtract D at the higher baryonic acceleration
from D at the lower acceleration. The same two fitted speeds enter
both interpolants of a galaxy. If the comparison spans fractions
h_Q and h_L of the two native log acceleration intervals, independent
errors at the original radial endpoints can change the difference by
at most (h_Q + h_L) B(f). The shape limit uses the smallest ratio
of the signed change to that sum across all tracks. A separate test
evaluates every corner of the four endpoint errors. We omit a shape
limit when the sign of the radial change differs among tracks or a
change vanishes.

The 10 per cent stress test uses the scale of the [SPARC speed
selection](../g451_sparc_1919315/). It holds the accepted views,
orientation, radius and baryonic acceleration fixed. It supplies no
likelihood, confidence interval or inference about the true errors
of any observed galaxy. A measured difference can also reflect gas
dynamics and the baryon distribution.

## Synthetic checks and registration

The [controls](controls.py) use 13,824 combinations per case, including
two zoom resolutions, three inclinations, eight azimuths per model,
three source grids per model and four projections. No stellar rotation
curve from G451 enters these [numbers](controls.json).

| Prescribed test | Strongest minimum gap (dex) | Speed error at a tie |
| --- | ---: | ---: |
| Constant offset with source grid variation | 0.1800 | 10.32% |
| Reduce one smoothed QUMOND view by 5% | 0.1354 | 7.78% |
| Two projections with opposite radial gradients | 0.1300 | 7.47% |

In the third case the ordering holds only inside the interval.
In a separate test we scaled all ΛCDM speeds by 1.12 and all QUMOND
speeds by 0.93. The outer minus inner change stayed at 0.384 dex and
its limiting fractional error stayed at 11.46 per cent.

Grammar passed the [130 analysis tests](suite.txt), [18 reader and
profile tests](reader.txt) and [isolated batch test with 47 tests](staged.txt).
[Job 1922012](binding.json) follows 1921447. It uses the same batch
script, resources and dependencies as 1921985 and includes the
[stellar selection analysis](../g451_selection_1921985/). Slurm assigned
priority 1 on submission despite the hold flag. We explicitly held
1922012, checked its script, arguments and resources, and released it
before retiring the superseded [unstarted registration](accounting.psv).
The ten monitored upstream jobs are unchanged in the [before](before.psv)
and [after](after.psv) records. The ID in [preflight](preflight.txt)
comes from a submission test. There is one pending registrar, with no
additional simulation jobs, checkpoints or backups.
