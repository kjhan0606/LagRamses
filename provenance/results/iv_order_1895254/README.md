# Temporal sensitivity of the response to reordered field samples

For the same imposed field distribution, a change in the order of the
samples leaves a small velocity difference at 20 Myr. The result changes
little when we halve the timestep. At 400 steps the average outward
velocity difference in the outer three rings is −0.00382 km/s, compared
with +0.64653 km/s for the [two histories with unequal exposure](../iv_path_1895142/README.md).
The histories test different contrasts.

[Radial profile](order.pdf) · [Time series](traces.csv) ·
[Ring differences](delta.csv) · [Diagnostics](result.json) ·
[Field schedules](../iv_ramp_1895211/README.md)

| Cycle minus slow at 20 Myr | 200 steps | 400 steps |
| --- | ---: | ---: |
| Mean outward velocity difference (km/s) | −0.003809 | −0.003818 |
| Mean azimuthal velocity difference (km/s) | −0.015982 | −0.015976 |
| Mean vertical velocity difference (km/s) | −0.000796 | −0.000803 |
| Outer minus inner residual from rotation (dex) | +0.0000341 | +0.0000335 |

Grammar 1895254 compared the [cycle](../iv_ramp_1895214/) and
[gradual](../iv_ramp_1895127/) runs with the
[200-step experiment](../iv_order_1895253/). The relative L2 change over
the seven rings was 0.289% in the radial component and 0.071% in the
azimuthal component. The table uses the standard baryonic reference
for the difference between RAR residual contrasts.

At 5 Myr the field strengths coincide, but the two discs have sampled
different distributions up to that time. The difference in outward
velocity is +0.4150 km/s. At 10 Myr each disc has experienced the same
distribution of field strengths, and the difference has fallen to
−0.00120 km/s. At 20 Myr the measured integral of the outward gravitational
acceleration difference is +0.00362 km/s. Ring velocities also respond
to pressure, centrifugal acceleration and gas transport. The sign of
the final velocity difference alone cannot identify a mechanism.

The differential energy change is −0.000668 of the initial gas energy.
The two work estimates leave residuals of +0.00000036 and −0.0000339.
The residual after integrating the torque is 0.00000072 of the initial
angular momentum, compared with a differential change of 0.00000141.
See the [work definitions](../iv_ramp_1895121/README.md). These small
differential signals require further checks of spatial resolution and
transport before a physical interpretation. The prescribed perpendicular
fields and fixed stellar disc do not sample a cosmological history.
