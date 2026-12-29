# Reordering the same external field samples in a gas disc

With 200 steps over 20 Myr the outer three rings of the DDO 154 model
show a mean difference of −0.00381 km/s in outward velocity when we
change the order of the applied accelerations. The azimuthal difference
is −0.01598 km/s and the vertical difference is −0.00080 km/s.
All differences are cycle minus slow. The change in the outer minus
inner RAR residual inferred from rotation is +0.000034 dex with the
standard baryonic reference.

[Schedules and radial profile](order.pdf) · [Ring differences](delta.csv) ·
[Summary](result.json) · [Design](../iv_ramp_1895211/README.md) ·
[Cycle run](../iv_ramp_1895213/) · [Slow run](../iv_ramp_1895066/)

Grammar 1895213 evolved the gas on a 128³ periodic grid with fixed stars
and a spatially uniform, perpendicular external field. Grammar 1895253
compared the two histories. Both integrate to 0.465 a₀ Myr. The sorted
samples agree within 1.1 × 10⁻¹⁷ a₀. The
[fixed density calculation](../iv_frozen_1895230/README.md) predicts
zero differential impulse to numerical precision for this pair.

In the earlier experiment the slow and fast histories had different
field integrals. Their outward velocity difference was +0.647 km/s.
The much smaller difference here limits the case for a large effect
from time ordering alone in this particular test. A finer timestep is
needed to assess numerical sensitivity. The experiment cannot establish
how a live stellar disc in a cosmological environment would respond,
or whether a signal could distinguish QUMOND from ΛCDM.
