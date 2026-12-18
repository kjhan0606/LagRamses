# Cooling tolerance at fixed hydro step

Grammar job 1776343 compares cooling_varmax 256, 1024, 2048 and 4096 at 32 hydro steps. The first two settings reuse 1776303 and 1776315. All eight histories use the same integrated intervals, fixed gas grids and initial gas at z=49. The change norms below use cell volume as the weight. The denominator is the norm of QUMOND minus Newtonian baryons at 4096.

| Field | Newtonian shift / separation | QUMOND shift / separation | Change of separation field / separation |
|---|---:|---:|---:|
| Density | 2.327e-4 | 2.327e-4 | 4.305e-8 |
| Peculiar velocity | 5.295e-8 | 5.309e-8 | 2.548e-10 |
| Acceleration | 2.141e-10 | 4.130e-10 | 2.013e-10 |
| Internal energy density | 1055 | 1055 | 1.637e-4 |
| Specific internal energy | 4506 | 4506 | 3.298e-4 |

The final tightening from 2048 to 4096 changes each internal energy density by 0.01296% relative to its own norm. The common shift overwhelms the separation of the two models. The apparent order of each energy field over the last three settings is 1.009. The acceleration fields show little sensitivity in this short test. This is no bound on the effects of cooling during galaxy formation.
