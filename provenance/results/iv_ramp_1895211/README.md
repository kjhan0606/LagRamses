# Does the order of the external accelerations matter?

The [gradual and rapid changes](../iv_history_1895094/README.md) gave
different gas velocities but had different time integrals of the
external field. Here we hold the full distribution of imposed field
strengths fixed. The original slow branch rises smoothly over 10 Myr.
The new branch traverses the same curve forwards, backwards and
forwards in those 10 Myr. Both continue in the strong field until
20 Myr. The extra passage is a controlled perturbation, with no
assumption that G451 underwent such a history.

## Matching the forcing

Let N be the total number of equal steps in 20 Myr and j the index
during the first half. The slow history evaluates the cubic smoothstep
at 2j/N. For the second history set k = 3j modulo N, then evaluate
the same cubic at 2 min(k,N−k)/N. Multiplication by three permutes
the residues modulo N for N = 200 and 400. It maps the pair of residues
j and −j to another such pair and leaves both endpoints fixed. Folding
these pairs onto the half interval therefore visits every sample once.

At a given time resolution both trajectories have the same starting
field, final field, duration at the final field, field integral
(0.465 a₀ Myr) and set of sampled field strengths. This also matches
the time integral of any instantaneous response to field strength at
fixed density and fixed orientation up to roundoff. It does not
require the response to be linear. With live gas, the density and
velocity at each encounter may be different.

The primary test uses the mean outward velocity in the three outer
rings at 20 Myr, cycle minus slow. Compare that difference across
the two time intervals. Check the force integrated over the gas,
vertical and azimuthal velocities, pressure, mass redistribution
and angular momentum before interpreting the RAR. A detectable
difference would require more than the frozen response. It could
reflect ordinary gas dynamics, and cannot identify a new gravity
law by itself.

## Launch record

| Grammar job | History and purpose | Effective input on Grammar |
| --- | --- | --- |
| 1895211 | Cycle, first step | /gpfs/kjhan/RAR_QUMOND/runs/iv_ramp_1895211/effective.nml |
| 1895213 | Cycle, 200 steps | /gpfs/kjhan/RAR_QUMOND/runs/iv_ramp_1895213/effective.nml |
| 1895214 | Cycle, 400 steps | /gpfs/kjhan/RAR_QUMOND/runs/iv_ramp_1895214/effective.nml |
| 1895066 | Slow, 200 steps | /gpfs/kjhan/RAR_QUMOND/runs/iv_ramp_1895066/effective.nml |
| 1895127 | Slow, 400 steps | /gpfs/kjhan/RAR_QUMOND/runs/iv_ramp_1895127/effective.nml |

[Build 1895200](../iv_ramp_build_1895200/) uses the same donor solver
as the [earlier diagnostics](../iv_ramp_1895121/README.md).
The first step reached 0.05 Myr. The starting force agreed with
the discrete reference to 8.28 × 10⁻¹⁴ in relative L2. The first
step checked the analytic schedules and the first two actual force
calls. The full comparison must verify the field and time log from
each completed evolution. All runs use adiabatic gas and fixed stars
in a uniform periodic box. Their input manifests include history.in.
