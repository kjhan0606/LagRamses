# Sensitivity to weak accelerations

After inspecting the tails of [the radial comparison](../peak_radial_change_1777215/),
we tested a sequence of lower cuts on the magnitude of each acceleration.
Each column uses its own median absolute value across all 343 locations
at that radius and time step, including outward forces. Every gas and
total estimate at both radii and time steps must pass. The last two
columns require all six changes to exceed the threshold with the same sign.

| Minimum in units of the median | Locations | Median absolute change (dex) | Above 0.05 dex | Above 0.10 dex |
|---:|---:|---:|---:|---:|
| 0 | 135 | 0.0382 | 44 | 19 |
| 0.10 | 127 | 0.0361 | 38 | 14 |
| 0.25 | 115 | 0.0328 | 31 | 7 |
| 0.50 | 96 | 0.0261 | 21 | 3 |
| 1.00 | 58 | 0.0210 | 9 | 0 |

The tail above 0.10 dex depends on including weaker fields. The cuts
also change the environments sampled, so these counts cannot separate
noise from a physical dependence on acceleration. Use the signed forces
alongside ratios in the zoom analysis. The cuts are exploratory.
