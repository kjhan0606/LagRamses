# Time resolution of the fast and slow changes in external field

At 20 Myr the mean outward velocity in the outer three rings differs by
+0.64653 km/s between the gradual and rapid changes. Halving the time
interval from 0.10 to 0.05 Myr changes this difference by −0.00011 km/s.
These histories have different integrated exposures. The comparison
isolates the response to the prescribed forcing, including its duration.

[Time series](evolution.pdf) · [Ring profiles](profiles.csv) ·
[Timing and budgets](convergence.json) · [Outer rings](outer.csv)

| Slow minus fast | 200 steps | 400 steps | Relative L2 change across seven rings |
| --- | ---: | ---: | ---: |
| Outward velocity (km/s) | +0.64665 | +0.64653 | 0.021% |
| Azimuthal velocity (km/s) | −0.08359 | −0.08357 | 0.041% |
| Vertical velocity (km/s) | −0.20271 | −0.20269 | 0.017% |

After 10 Myr both branches have the same imposed field. At that time
the integral of the outward gravitational acceleration difference in
the evolving discs is +0.66551 km/s and the measured outward velocity
difference is +0.66206 km/s. By 20 Myr they are +0.67230 and +0.64653
km/s. The difference between these measures need not vanish. Pressure,
rotation and transport through the ring boundaries also affect radial
motion. Integrating the force at [fixed density](../iv_frozen_1895230/README.md)
gives +0.66515 km/s at 20 Myr.

The difference in the outer minus inner RAR residual at 400 steps is
−0.000484 dex from the force and −0.000282 dex from rotation with the
standard baryonic reference. It does not measure a comparison between
two gravity theories.

## Scope and work estimates

Grammar 1895142 compared [fast](../iv_ramp_1895126/),
[slow](../iv_ramp_1895127/) and [weak](../iv_ramp_1895128/) histories
to the [earlier runs](../iv_history_1895094/README.md). The fast and weak
branches match over the first 8 Myr. The 128³ grid, fixed stars, vertical
external field and periodic box are common to both time resolutions.
Spatial convergence and star formation remain outside this test.

The slow minus fast difference in the gas energy change is −0.002011
in units of the initial gas energy. Subtracting work estimated from
the cell momenta leaves +0.0000081. Subtracting work estimated from
density changes leaves −0.002241. The latter exceeds the magnitude of
the energy difference. The two [work estimators](../iv_ramp_1895121/README.md)
sample different representations of mass transport. Timestep agreement
of the velocities cannot resolve this discrepancy or establish energy
conservation. The residual in angular momentum after subtracting torque
also exceeds the differential change in angular momentum.
