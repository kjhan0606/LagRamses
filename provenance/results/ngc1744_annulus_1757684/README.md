# NGC 1744 driven motions in an isothermal gas annulus

Grammar 1757684 at 180b97ec uses the harmonic_zero_A map from the [photometry sweep](../ngc1744_sky_1751511/README.md). The [driver](../../tools/ngc1744_annulus.py) uses the same [annulus solver](../../tools/rar_annulus.py) as DDO 133. The batch checks the source against the earlier solver after exposing angular scale, inclination and sampling radii as arguments. The same six outer rings and beam as the [cold forecast](../ngc1744_harmonics_1757653/README.md) enter the comparison. No observed velocities enter.

## Scope and assumptions

Use the monopole and m=2,4 components of the resolved planar accelerations. NFW adds only to the Newtonian monopole. Each model starts from its own pressure-supported equilibrium with the same smoothed H I radial density. The annulus covers 64 to 256 arcsec with closed radial boundaries. Dispersion is 8 km/s, pattern speed 10 km/s/kpc, damping rate half the equilibrium angular speed, and the force ramps over 5 Myr. These choices carry over from DDO 133 without fitting the NGC 1744 velocities. The fixed gravitational source and the observed H I beam weights do not respond to the evolved tracer. This short response test omits self-gravitating gas evolution, feedback and cosmic assembly.

The three meshes use 4, 2 and 1 arcsec radial spacing and 64, 128 and 256 azimuths. The gravity grid stays fixed. For each solver configuration the unforced projection must agree with equilibrium to 1e-10 km/s. Each recorded step checks positive density and normalized mass and angular balance errors below 1e-11, accounting for applied torque. The [checks](products/checks.csv) include the velocity extrema and time steps.

## Reading the diagnostics

The [summary](products/summary.csv) separates two comparisons.

* In each evolving pair, match the control to QUMOND by fitting a constant and slope in the log C1 ratio against radius at that epoch. Apply this scale to all three coefficients. The columns third and shape give the remaining LOS RMS differences in (C3,S3) and C1. The q_change and h_change columns compare unscaled third harmonics to the next coarser gas calculation at the same age.
* Independently, define T as the scaled cold QUMOND minus NFW third-harmonic vector for this map in the [previous experiment](../ngc1744_flowtest_1757666/README.md). Define D as the change in NFW third harmonics from the initial pressure-supported disc. The fraction column is T·D / (T·T), which can be negative or exceed unity. The remaining column is RMS(T−D). The fraction alone cannot measure mimicry because D may also contain a perpendicular component. This diagnostic compares vectors and does not add the evolving NFW field to the cold model as a physical prescription.

[Rings](products/rings.csv) record both projections in km/s. LOS RMS squares the coefficients, sums over harmonics and divides by twice the ring count before taking the square root.

## Conditional results

At least 99.85 percent of the beam weight at every position lies within the annulus. The driver normalizes the retained weights. The cold target RMS is 0.669 km/s. On the finest gas mesh the NFW perturbation reaches 0.600 km/s at 90 Myr. Its projection along the target is 0.435 times the target, yet the residual RMS is still 0.646 km/s. A similar amplitude does not guarantee the required phases and radial pattern.

| Myr | Evolved third gap | Evolved C1 shape gap | NFW response | Cold target remaining |
|---:|---:|---:|---:|---:|
| 0 | 0.031 | 0.042 | 0.000 | 0.669 |
| 30 | 0.633 | 0.082 | 0.259 | 0.672 |
| 60 | 1.124 | 0.208 | 0.452 | 0.659 |
| 90 | 1.443 | 0.336 | 0.600 | 0.646 |

The evolved third gap at 90 Myr runs from 1.395 through 1.427 to 1.443 km/s as resolution increases. At that epoch changes in the individual QUMOND and NFW third harmonics fall from 0.100 and 0.034 to 0.052 and 0.018 km/s. These changes probe the joint gas mesh and time integration only. Growth over the run underscores sensitivity to the assumed forcing age. The present comparison cannot fix that age from data or demonstrate observational separation. Test the density pattern, pattern speed, other stellar reconstructions and gravity resolution before using the signal for inference.
