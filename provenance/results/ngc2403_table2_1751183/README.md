# NGC 2403 at fixed box size and halo

Grammar 1751183 completed in 1 h 7 min 59 s. Both calculations
use the same 256 kpc periodic box, FR02 profile, scale heights,
six contrast radii and nine halo assignments. The finer solution
halves the cell width to 62.5 pc. Each solve resamples the disc.
Two widths cannot establish a convergence order. The 125 pc replay
reproduces all 64 speeds for all three fields to within 10⁻⁶ km/s.

| M/L | Cell (pc) | QUMOND (dex) | Nominal NFW (dex) | QUMOND minus NFW (dex) | Mean outer residual QUMOND / NFW (km/s) |
|---|---|---|---|---|---|
| 0.50 | 125 | 0.036613 | 0.032475 | 0.004138 | −11.797 / −36.425 |
| 0.50 | 62.5 | 0.037142 | 0.032974 | 0.004168 | −11.777 / −36.422 |
| 0.70 | 125 | 0.037700 | 0.035962 | 0.001739 | −5.461 / −33.335 |
| 0.70 | 62.5 | 0.038240 | 0.036499 | 0.001741 | −5.444 / −33.332 |

The observed pair contrast is 0.00283 dex with a linear independent
error of 0.02146 dex. On the finer grid the nominal separations are
0.194 and 0.081 times the error. The mean residual uses 22 rings at
10 kpc and beyond. For M/L = 0.70 all three masses retain the sign
change between the low and nominal concentrations on each matched
grid. Mixing widths permits either sign at the highest mass and
lowest concentration. The stored gap uses QUMOND minus NFW, opposite
to the sign convention of the concentration table in Paper I.

Both original manifests passed on GPFS. Run sha256sum -c artifacts.sha256
in this directory for the archived numerical results.
