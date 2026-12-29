# Does the direct gravitational impulse explain the radial response?

Holding the initial gas distribution fixed gives an outward velocity
difference of +0.665 km/s between the gradual and rapid histories in
the three outer rings. The [live disc](../iv_history_1895094/README.md)
gave +0.647 km/s. The difference of 0.019 km/s is about 3 per cent
of the live result. The direct impulse accounts for most of the
initially reported response. It would be premature to attribute it to
a separate memory of the gas.

| Slow minus fast at 20 Myr | Fixed density (km/s) | Live gas (km/s) | Live minus fixed (km/s) |
| --- | ---: | ---: | ---: |
| Outward | +0.66515 | +0.64665 | −0.01850 |
| Vertical | −0.21079 | −0.20271 | +0.00808 |
| Azimuthal | 0.00000 | −0.08359 | −0.08359 |

[Velocity comparison](../iv_order_1895251/impulse.pdf) ·
[All seven rings](impulses.csv) · [Force samples](fields.csv) ·
[Checks and contrasts](summary.json)

## Calculation

Grammar 1895230 used the initial gas and fixed stellar profile from
the 128³ DDO 154 runs. It computed the Newtonian field once. For each
of 201 values of the perpendicular Newtonian external field, it
recomputed the phantom density and solved the periodic Poisson equation
for the total internal field. The endpoints reproduce the gas-weighted
radial force in the [initial profiles](../iv_layer_1894901/layer.csv).
Each ring has the same cell weights at every time.

The estimate integrates the signed difference of the two internal
accelerations by the trapezoid rule. For the 200-step comparison the
input fields match every logged force evaluation. The calculation
with 400 intervals samples the same prescribed functions more often.
It changes the radial estimate by less than 1.7 × 10⁻⁷ km/s in every
ring. This tests temporal sampling of the fixed solution only.
The live quantities in this table all use 200 hydrodynamic steps.

The largest absolute radial discrepancy in any of the seven rings is
0.021 km/s. The L2 norm of the discrepancy is 3.14 per cent of the
live profile norm. The integrated azimuthal acceleration vanishes to
roundoff for these fixed, axisymmetric mass distributions. Annular
rotation can still change as gas flows between radii. This estimate
omits that transport, changes in pressure and centrifugal acceleration,
and any shift in the density that sources the field.

## Test of time ordering

In the [reordered experiment](../iv_ramp_1895211/README.md) the two
schedules visit the same field values for equal times. The fixed
solution gives a differential impulse below 10⁻¹² km/s in every
component and ring. This cancellation follows from the construction,
independently of how nonlinear the instantaneous response is. Only
the corresponding live experiments can test a departure from this
prediction. The prescribed orientations, short durations, fixed stellar
distribution and periodic box limit the interpretation to a controlled
disc experiment.
