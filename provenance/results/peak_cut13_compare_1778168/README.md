# Spatial acceleration differences in the paired gas runs

Grammar 1778168 compares [L13](../peak_cut13_series_1778153/) with
volume averages over eight children in the corresponding L14 runs.
Every cell in the two cubes is a tagged leaf at the required resolution.
We form vector differences between points separated along a coordinate
axis. For the residual we subtract the mean vector difference separately
for each direction. The statistic is the rms norm of the L13 minus
restricted L14 increments divided by the rms norm of the latter.

| Cube on L13 | Component | QUMOND difference (%) | Newtonian gas difference (%) | L14 QUMOND / Newtonian gas rms |
|---|---|---:|---:|---:|
| 48³ | Full | 0.03058–0.03068 | 0.03040–0.03050 | 8.1068–8.1070 |
| 48³ | Residual | 0.1249–0.1276 | 0.0962–0.0973 | 8.092–8.133 |
| 96³ | Full | 0.03124–0.03140 | 0.03077–0.03096 | 8.1071–8.1074 |
| 96³ | Residual | 0.1958–0.1974 | 0.1601–0.1606 | 8.116–8.135 |

Ranges enclose the four separations of 182, 365, 729 and 1458 physical pc
at a = 0.01007596192292711. All ratios compare rms increments over
the same positions. They are not local circular-speed ratios. With only
two resolutions we cannot infer a convergence order or extrapolate to a
continuum solution. In particular, these runs share the same baryon-only
seed and do not quantify the effect of adding a CDM halo.
