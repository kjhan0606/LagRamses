# QUMOND growth after reversing the long waves

Grammar 1778533 compares runs 1776096 and 1777188. Both used the same
unmodified minmod executable for 621 steps. Neither used the recovery
procedure for the original sign. Both reverse the initial density and
velocity modes longer than 25 Mpc/h. Only 1776096 includes the shorter
waves in the initial conditions.

At each fixed site, F and L denote the change in gas density contrast
in the full and long-only runs from z = 99 to a = 0.020007157295234.
The filter selects dimensionless wave numbers 4 through 112 in the
100 Mpc/h box and applies a Gaussian of width one grid cell.
The score is 1 − sum((F − L)²) / sum(F²), without a fitted amplitude or
mean subtraction. Zero corresponds to predicting no change everywhere.

| Sites chosen before reversal | Count | Score | Matching signs |
|---|---:|---:|---:|
| Random | 8192 | 0.9267 | 7248 |
| LCDM peaks | 13610 | 0.9278 | 12055 |
| QUMOND peaks | 54 | 0.4482 | 35 |
| Selected pilot sites | 6 | −0.7146 | 4 |

Long waves alone reproduce much of the short-scale growth at random
sites. The agreement weakens at the original QUMOND peaks. The six
pilot sites overlap the peak samples and were chosen for their responses.
They cannot estimate a population frequency. The labels identify sites,
and both fields here evolved with QUMOND. These are fixed comoving cells
in one realization, not matched galaxies or rotation curves.
