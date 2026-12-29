# Response of a DDO 154 gas disc to a sudden change in gravity

Grammar job 1894903 repeated the [initial test](../iv_layer_1894901/README.md)
through 20 Myr. One copy of the disc stayed in the weak field (0.003 a₀).
The other experienced a tenfold increase along the disc normal at time
zero. Across the three outer rings, the switch increased the mean outward
velocity by 3.415 km/s and lowered the mean azimuthal velocity by 0.335 km/s.
The two outputs differ in age by 157 years. The outward response per Myr
averaged 0.1704 km/s over this interval, close to the 0.1734 km/s per Myr
measured over the first step.

| Preparation and field | Time (Myr) | vR at 5.876 kpc (km/s) | vφ there (km/s) | D from gravity (dex) | D from rotation (dex) |
| --- | ---: | ---: | ---: | ---: | ---: |
| [Weak throughout](weak/final.csv) | 20.04774 | 0.0195 | 44.490 | +0.06351 | +0.03189 |
| [Weak to strong](jump/final.csv) | 20.04790 | 3.6319 | 44.141 | −0.08525 | +0.03251 |
| [Strong throughout](strong/final.csv) | 20.05314 | 0.0069 | 28.134 | −0.13179 | −0.16689 |

The last row uses a separately prepared disc. It provides a second
check on evolution at constant field. Across seven rings, the L2 norm
of the radial drift rate in the constant fields is 1.47% and 2.40% of
the differential response for weak and strong fields. The corresponding
azimuthal ratios are 125% and 146%. The radial motion stands out against
both controls. The much smaller change in rotation requires further
tests of the gas dynamics and resolution.

D measures the mean log residual about the empirical RAR in the outer
three rings minus that in the inner three. The switch changes D by
−0.14875 dex using the radial force in the midplane and +0.000626 dex
using the azimuthal gas velocity. At 5.876 kpc the switched disc has
already lost nearly half the radial force relative to the weak control,
while the rotation speeds differ by only 0.350 km/s. We cannot infer
the instantaneous force from rotation alone during this transient.

## Limits and reproducibility

The three adiabatic runs have a 128³ uniform grid, a periodic 20 kpc
box and a fixed stellar profile. They omit cooling and feedback. Gas
mass agrees with the initial mass within 3 × 10⁻¹⁶. The saved forces
precede the final gas update. Their relative L2 differences from fresh
discrete solutions of the final density are below 0.00032. The reported
D uses those fresh solutions. The endpoint log diagnostic econs ranges
from 0.0660 to 0.0786. The [earlier assessment](../iv_disc_1894638/README.md)
explains why the two Poisson solves complicate its interpretation.
We have no independent energy balance for these endpoints. The old
budget for a different seed cannot be transferred to this experiment.

[Run settings](policy.txt) · [Changes by ring](changes.csv) ·
[Component tests](summary.json) · [Source revision](revision.txt)

The two copies end in different fields. To separate the path from
the present field, the [next experiment](../iv_ramp_1895061/README.md)
starts both histories from the weak disc and matches their final fields.
