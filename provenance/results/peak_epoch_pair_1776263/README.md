# First compact zoom step at a common expansion factor

The LCDM timestep in 1775793 overshot the endpoint of the two gas
calculations. Job 1776236 reproduced the LCDM time table and inverted
its first interval to determine aexp_step_limit. Job 1776256 applied
the resulting limit with unchanged executable, source tables and
initial fields. The seven cooling clocks agreed with one another.
The run completed in 8m26s without snapshots or backups. The particle
inventory recorded 49,970,817 CDM particles across the box. The
level-14 multigrid errors were 5.762e-5 and 2.404e-4. The latter
exceeds the relative threshold. The solver also accepts an absolute
residual test. It stopped after six iterations without a failure warning.

Job 1776263 checked all three outputs at a = 0.01000222816632185.
The code uses 3.08e24 cm per Mpc. We integrate a² over the linear
time-table interval from the single-precision GRAFIC starting scale
factor. The LCDM log provides an independent record of the cooling
interval. For the baryon-only runs we reconstruct the interval.
The continuous flat matter plus Lambda solution uses the same unit
conversion. The fractional difference is local to this first step.

| Run | Time table (yr) | Continuous (yr) | Specific gas energy (km²/s²) |
|---|---:|---:|---:|
| LCDM 1776256 | 5733.51 | 5753.13 | 1238.82 |
| QUMOND 1775939 | 14492.44 | 14542.03 | 3.66654 |
| Newtonian gas 1775940 | 14492.44 | 14542.03 | 3.65551 |

Specific energy includes kinetic and internal energy. The entries
are full-volume totals divided by the gas mass. Initial peculiar
velocities, transfer functions and backgrounds differ between LCDM
and QUMOND. Their energy ratio cannot identify an effect of the
gravity law. Only the two baryon-only calculations share the gas
initial fields. No galaxy formed during this initialization test.
