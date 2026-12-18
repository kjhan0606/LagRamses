# 35 pc force convergence for the synthetic ring

Job 1776892 solved the two Poisson equations for four fixed configurations
at z=0. The Newtonian and QUMOND iteration counts were 90/104 and 89/104
on the wide mesh, and 95/110 and 95/110 on the restricted mesh. All eight
recomputed residuals met 1e-9. The 160-vector restart used here applies
to this diagnostic build only. The failed run 1776686 used 40 vectors.
The restart comparison in 1776992 covers levels 19–21.

The isolated three-radius acceleration contrast is −0.000273958 dex.
The wide and restricted meshes give −0.000280832 and −0.000274962 dex.
The shift between meshes is 2.14% of the absolute isolated contrast.
The maximum change of the azimuthally averaged speed gap at these three
radii is 0.00225 km/s. See 1776993 for the angular dependence and
1776898 for correlated errors over 14 radii.

| Finest scale | Diameter, max | Opposite 45° sectors, max | Full annulus |
|---|---:|---:|---:|
| 71 pc | 63.43% | 40.36% | 11.04% |
| 35 pc | 9.36% | 7.56% | 2.14% |

All percentages use the absolute isolated three-radius contrast as
denominator. On the 14-radius metric the shift has a norm of 0.43–0.49%
of the isolated shape difference. That difference itself spans only
0.54–0.66 noise units. The calculation uses NGC 2403 radii and errors
without its observed speeds. The halo matches the smooth disc by design.
This synthetic experiment does not constrain a cosmological halo or
establish that any particular observed galaxy discriminates the models.
