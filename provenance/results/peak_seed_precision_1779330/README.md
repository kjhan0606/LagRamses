# Effect of float32 storage on filtered GRAFIC velocities

Grammar 1779330 (664be371) reproduced the two initial arrays in
[1779313](../peak_seed_velocity_1779313/) exactly. Assuming rounding to
nearest, we assigned each stored component half the larger adjacent
float32 spacing and propagated the absolute filter coefficients. Taking
the norm over all 343 sites and three axes gives the following bounds
relative to the measured norms. This calculation assumes no cancellation
of component errors.

| Radius (pc) | Q seed | LCDM seed |
|---:|---:|---:|
| 365 | 4.30% | 0.000507% |
| 729 | 3.81% | 0.000528% |
| 1000 | 3.29% | 0.000512% |

At 729 pc the Q error bound is 0.000178 m/s against 0.004656 m/s
measured. Final GRAFIC rounding alone cannot explain the difference
from 303.50 m/s in LCDM. The bound does not cover earlier operations
in the transfer or IC generators, snapshot evolution, or systematic
differences between the models. It is large enough to matter for
percent-level comparisons and for the sign of a near-zero cosine.
