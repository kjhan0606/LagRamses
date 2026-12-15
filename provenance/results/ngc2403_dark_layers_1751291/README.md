# NGC 2403 dark mass in two equal-volume bands

Grammar 1751291 completed 360 optimizations in 378 seconds. Both
manifests and the archive consistency checks passed. See
[the protocol](../../ngc2403_dark_layers.md) for the geometry and controls.

The table uses the 128 kpc box with 62.5 pc cells, the expanded density
library and spherical radii from 2 to 16 kpc. Every fit uses the midplane
and two vertical forces at all 64 radii. The tolerance applies separately
to each acceleration component, in units of 10^-12 m/s². Each mass
column gives a separate minimum in billions of solar masses. The
contrast subtracts the mass in 0.5 ≤ |z| < 1 kpc from the mass in
|z| < 0.5 kpc. A spherical density has zero contrast.

| QUMOND M/L | Tolerance | Near-plane mass | Contrast |
|---|---:|---:|---:|
| 0.50 | 4 | 7.108 | 1.058 |
| 0.50 | 8 | 4.302 | 0.127 |
| 0.50 | 12 | 2.483 | 0.000 |
| 0.70 | 4 | 7.932 | 1.790 |
| 0.70 | 8 | 5.294 | 0.642 |
| 0.70 | 12 | 3.632 | 0.289 |

At tolerance 4 the minimum contrast spans 1.030–1.062 and 1.761–1.791
across the five grids, respectively. With the original six axis ratios
the corresponding values on the tabulated grid were 1.118 and 1.837.
The shell contrast can vanish even for a globally flattened halo.
The positive minima depend on the force tolerance, allowed stellar
mass and finite density library. No observed vertical accelerations or
empirical halo-shape prior enter the fit. A zoom comparison must use
the same physical apertures and independently resolve the two bands.
