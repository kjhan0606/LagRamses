# Residual acceleration after a local amplitude fit

Grammar 1776494 used the paired position arrays from [1776458](../peak_fixed_source_1776458/) and [1776475](../peak_fixed_source_1776475/). Each fit uses the same gas in both gravity calculations and the LCDM particle field in the Newtonian calculation. The first key in summary.json denotes site selection. The second key identifies the common gas map. Arrays of three numbers list the 10th, 50th and 90th percentiles.

For each aperture subtract its mean acceleration from each vector field. Stack the three components over all cells to form vectors L and Q. The least-squares scalar multiplying L is max(0, Q·L / L·L). The minimum residual relative to the Q norm is sqrt(1 − max(0, cos θ)²). This statistic includes directional and spatial variation, even if the RMS amplitudes are similar.

| Radius in cells | Q/L RMS, central 80% | Median Q/L | Median relative residual | Median absolute residual shift with LCDM time step |
|---|---:|---:|---:|---:|
| 2 | 0.485 to 0.840 | 0.613 | 0.206 | 0.000540 |
| 4 | 0.494 to 0.822 | 0.614 | 0.188 | 0.000385 |

The table uses the LCDM gas at 8,192 random centres in a periodic 256 cubed parent near z=49. The median Q/L ratio in each of 64 equal subvolumes ranges from 0.502 to 0.779 at radius two. These are descriptive ranges in one realization. The apertures can overlap. The QUMOND gas substitution at radius two gives a much larger median residual of 0.990 with the same LCDM particle field, which did not coevolve with this gas. The test does not establish the origin of the mismatch or a signal in galaxy rotation curves.
