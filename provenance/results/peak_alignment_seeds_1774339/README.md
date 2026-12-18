# Paired velocity fields across eight draws at z = 99

Grammar 1774339 reused the 414 gas peaks selected in [1772856](../peak_random_parent_1772856/README.md).
For each draw we also sampled 512 uniform control locations without
replacement. Each pair uses common white noise and different signed
velocity transfers. We computed the correlation after subtracting each
local mean. The table gives the median of eight within-draw medians,
so a draw with more peaks carries no extra weight.

| Radius (comoving Mpc/h) | Locations | Full | Wavelengths ≤25 Mpc/h | Draws with lower median | Draws with negative filtered median |
| --- | --- | ---: | ---: | ---: | ---: |
| 1.5625 | Q peaks | 0.1694 | −0.0873 | 8 | 7 |
| 1.5625 | Uniform | 0.1559 | −0.0834 | 8 | 8 |
| 3.125 | Q peaks | 0.1987 | −0.1642 | 8 | 8 |
| 3.125 | Uniform | 0.2018 | −0.1110 | 8 | 8 |

The reconstruction omits zero and Nyquist planes for a unique velocity
derivative. At the 54 seed-zero peaks the largest absolute correlation
difference from the stored [MUSIC fields](../peak_parent_alignment_1774336/README.md)
was 0.000480 over both radii and filters. The comparison includes the
different treatment of Nyquist modes and storage precision. The uniform
locations here differ from the 8,192 controls of the separate MUSIC test.

The result measures sensitivity to the initial wavelength range. No
gravity solver or nonlinear evolution enters this calculation. The Q
input is a GR baryon-only transfer with a Lambda-like background.
