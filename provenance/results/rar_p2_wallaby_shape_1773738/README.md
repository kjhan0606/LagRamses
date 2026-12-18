# Rotation curve shape in six DR1 galaxies

Grammar 1773738 used the [six original DR1 candidates](../rar_p2_wallaby_mockvel_1769270)
and the [odd spectral projections](../rar_p2_dr2h_shape_1773557) used for
J130235. The script checked the archived first moments and noise matrices.
We used only mock spectra. The fit assumes fixed geometry, a known receding
side and a known pair of rotation curves for each draw. For each of 768
evaluation draws we summed squared signal distances across galaxies, then
converted the combined distance d to an equal-prior accuracy Φ(d/2).
The joint table uses all to denote the complete sample in the omission column.

We held each pair's midpoint fixed and removed a fitted straight line from
its intrinsic speed difference before computing the spectra. Five galaxies
have three rings, so just one second difference remains in each. The sixth
has four rings. Curvature on these scales can arise from smooth profiles.
It cannot establish a response to a specific gas ring.

| Galaxy | Constant SFR | Formed mass |
|---|---:|---:|
| J103523−281855 | 63.67% | 65.55% |
| J104016−274630 | 68.23% | 72.93% |
| J123636+063715 | 57.31% | 59.58% |
| J124350−003344 | 76.20% | 80.94% |
| J124433−021916 | 56.99% | 60.19% |
| J124531−003203 | 71.36% | 68.97% |
| Combined | 87.34% | 90.64% |

Removing group 42847 (J124350−003344) gave the lowest combined values
of 80.94% and 83.45%. No sample selection changed. The paired ideal
experiment cannot establish accuracy with unknown model parameters.
