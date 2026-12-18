# Where gas internal energy first becomes negative

Grammar 1779815 completed two steps with the 1779808 hydro probe.
Its old four-stage parser failed after the solver finished. Grammar
1779825 checked the saved inputs, binary and all five stages on eight
ranks. The original job remains FAILED. The earlier 1779774 probe
placed two calls in the MHD branch and missed the hydro kick.

Each row covers 256³ leaf cells. The keys in probe.json use zero-based
step and stage. Counts are per update and do not identify unique cells.

| Stage | Measured state | Step 0 negative | Step 1 negative |
|---|---|---:|---:|
| 0 | Before godunov_fine | 0 | 0 |
| 1 | After flux update and reverse exchange, before set_uold | 73,232 | 534,095 |
| 3 | After set_uold including the gravity kick | 73,232 | 534,095 |
| 4 | After gravity synchronization | 73,232 | 534,095 |
| 5 | After cooling | 0 | 0 |

Stage 4 matches the printed minimum and count on each rank in
1774585. The explicit kicks therefore occur after the first detected
loss of positivity. The predictor still uses gravity. This test cannot
isolate reconstruction, the Riemann flux or its timestep dependence.
Cooling restores positive states but cannot validate the thermal history.
Exclude this large-step run from physical temperature comparisons.
