# First QUMOND step with level 22 enabled at q_PP

Job 1791224 used 5f137e8a and the c457998a executable on 16 ranks.
The solver completed in 1185.475 seconds. Its analysis failed because
it expected seven cooling records. The solver reports the inventory
at each of the fifteen levels from 22 down to 8. Job 1791339 stopped
before the log analysis because a file pattern matched output_policy.txt.
Grammar 1791343 verified the original run without repeating evolution.
It required the full set of records, 47,607,589 leaves and unchanged
inventories across each of the eight empty levels to 1e−12 relative.
The original run had no output or backup directory.

The [original L14 calculation](../peak_qpp_first_q_1790427/) and this
run give identical gas mass, marked gas mass, energy, rms accelerations
and iteration counts at the precision in summary.json. The level tracer
mass changed in its last printed digit. The residual was below 1e−9.
The initial mask predicts the final marked gas fraction to 2.43e−8
relative. The [ΛCDM run](../peak_qpp_deep_l_1791225/) reached the same
scale factor of 0.01000222816632185. Neither calculation filled L22
or formed stars. A high maximum level alone cannot demonstrate force
convergence in an evolved galaxy.
