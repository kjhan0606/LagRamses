# Local gradients in the initial L13 baryon density

Grammar 1775721 independently reproduced the [finest density rms](../peak_pilot_scales_1775708/)
in each of two nested apertures in the l_PP zoom at z = 99.
Each L12 volume contains eight L13 samples. We remove their mean and
the three orthogonal components linear in position. The remaining
variance fraction measures departures from a constant local gradient.
It does not diagnose nonlinear gravitational evolution. We also take
second differences along all three axes, including across L12 faces.
The table uses the larger aperture (1,052,672 octets).

| Initial baryon field | Within-octet rms | Residual variance fraction | Second difference rms | Storage bound |
|---|---:|---:|---:|---:|
| Baryon-only GR input for QUMOND | 4.024e−7 | 2.778e−7 | 9.877e−10 | 2.328e−10 |
| LCDM | 4.531e−2 | 0.3080 | 9.006e−2 | 2.871e−8 |

The storage bound allows one float32 spacing at each sample, adds
absolute errors with weights 1, 2 and 1, then takes the rms over
positions and axes. The Q input exceeds this bound by a factor of
4.24. Final rounding alone cannot account for the second differences.
The bound says nothing about earlier transfer, interpolation or MUSIC
errors. Nearly all within-octet variation in the Q field comes from
a smooth gradient. This is a statement about one initial condition
and the adopted transfer prescription. Compare QUMOND with Newtonian
evolution of this same input to isolate gravity. A direct comparison
with LCDM includes a large initial difference in small-scale structure.
The input manifest refers to the original Grammar directory.
