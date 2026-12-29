# Does the sign of the force dipole survive projection?

For a single line of sight the sign can reverse even with complete rings
and a known disc geometry. At 100 Myr the orientation average of the
outer velocity difference is +0.416 km/s. The difference is negative
for 39.6 per cent of uniformly distributed directions. This experiment
concerns test particles in fixed gravitational potentials.

[Per ring](rings.csv) · [Viewing angles](views.csv) · [Summary](result.json) ·
[Force dipole](../iv_offset_1895410/README.md)

## Projection

The x axis points to the single neighbour. Let θ be the disc azimuth
from that axis and α the azimuth of the line of nodes. We divide the
line-of-sight velocity by sin i and fit the constant, first and second
angular harmonics. Let Z be the cosine coefficient of order two plus
i times the sine coefficient. For complete, uniformly sampled rings
with planar velocity components x and y we have

    H = mean[(x − i y) exp(2iθ)]
    J = mean[(x + i y) exp(2iθ)]
    −i exp(−iα) Z = H − exp(−2iα) J.

H and J measure contributions from orders one and three in the polar
velocity components. We take the negative real part of the last line
so the initial response has the sign of the potential gradient. A
constant Cartesian velocity contributes zero. The J term averages to
zero for uniformly distributed α. It can dominate at a particular α.
One velocity map cannot supply other views of the same galaxy.

## Results

Grammar 1895452 used the 62.5 pc AMR fields for one companion and the
symmetric pair. The difference is single minus pair in QUMOND minus
the corresponding Newtonian difference. The symmetric control contributes
negligible second harmonic in each model. The common initial circular
speed is set by the isolated QUMOND disc. This prescribes a common
axisymmetric background for the two trajectory calculations.
We use the three outer interior rings at 5.88, 6.46 and 7.05 kpc and
one angle per disc. The first and last tabulated radii are excluded
from summaries because the trajectories there can sample extrapolated
circular speeds.

| Time (Myr) | Mean (km/s) | Minimum (km/s) | Maximum (km/s) | Positive fraction |
| ---: | ---: | ---: | ---: | ---: |
| 10 | 0.063 | −0.075 | 0.200 | 0.651 |
| 20 | 0.123 | −0.151 | 0.397 | 0.649 |
| 50 | 0.282 | −0.396 | 0.961 | 0.636 |
| 100 | 0.416 | −0.886 | 1.719 | 0.604 |

The envelopes and fractions use the analytic angular dependence.
The 180 projections independently check the mean and variance. At
0.01 Myr the initial velocity response agrees with the saved force
dipole. Doubling the orbit integration from 32 to 64 steps and the
angular sampling from 64 to 128 changes the complex velocity estimates
by at most 0.000051 km/s. The projected third harmonic of the earlier
[orbit calculation](../peak_ddo154_trace_1793839/) is reproduced.

The test uses no gas pressure, stellar motion, live dark matter,
vertical motion, beam or noise. The direction average can guide a
population test only if the sample geometry, orientation weights
and individual companion directions are independently constrained.
The angular fractions are not detection probabilities.
