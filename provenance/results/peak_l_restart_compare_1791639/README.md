# Effect of one additional restart on the early ΛCDM zoom

Grammar 1791639 compared the two endpoints of [1791636](../peak_qpp_restart_1791636/).
The analysis matched all 49,970,817 CDM particles by unique ID.
Masses and levels agree exactly. The rms periodic displacement was
8.97e-10 pc and the rms velocity difference was 8.41e-8 km/s.
The maxima were 2.25e-8 pc and 2.12e-6 km/s, respectively.

The table uses tagged L14 cells at least six grid steps from missing
field data in the taxicab metric at all three outputs. For nonzero
separations we subtract vectors along each grid axis and require every
cell on the segment to pass the cut. A zero separation denotes the
vector itself. One cell spans 91.20 physical pc at the endpoint.

The error is the rms vector difference between the two endpoints.
The two ratios use the continuous endpoint rms and the rms change
from step 10 to 11 on the continuous path as denominators. Acceleration
is in m/s² and velocity in km/s. The measurements refer to the fields
stored before the next Poisson solve.

| Gas field | Cells apart | Samples | Error | Error / rms | Error / change |
|---|---:|---:|---:|---:|---:|
| gravity | 0 | 29550305 | 2.873e-16 | 2.501e-6 | 6.363e-3 |
| gravity | 1 | 88266534 | 9.935e-18 | 1.638e-5 | 1.183e-3 |
| gravity | 4 | 87136725 | 3.602e-17 | 2.362e-5 | 3.892e-3 |
| gravity | 16 | 82818179 | 1.041e-16 | 2.233e-5 | 1.027e-2 |
| velocity | 0 | 29550305 | 1.417e-7 | 2.392e-9 | 9.614e-6 |
| velocity | 1 | 88266534 | 4.900e-9 | 2.135e-8 | 5.871e-6 |
| velocity | 4 | 87136725 | 1.777e-8 | 2.199e-8 | 1.080e-5 |
| velocity | 16 | 82818179 | 5.137e-8 | 2.053e-8 | 2.108e-5 |

For the acceleration difference across 16 cells, restarting changes
the result by about 1.03 per cent of the change over this short step.
The [energy diagnostic](../peak_source_history_1791653/) also skipped
a full update. We have not established a causal relation between these
observations. This experiment covers a single interval on one early
mesh. It cannot bound accumulated errors in a galaxy simulation.
The other depth cuts and the sample geometry are in summary.json.
