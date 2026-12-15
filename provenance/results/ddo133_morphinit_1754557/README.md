# Initial gas equilibrium across DDO 133 viewing geometries

Grammar 1754557 (0770a6b) used the initial states of the 190-track experiment submitted as 1754533 (96aadcf). The later revision extracted the unchanged input preparation into a shared function. The [views](products/views.csv) include nine [P3 deprojections](../ddo133_remap_1754481/) and the Iorio centre at 38.9° inclination and 20° position angle. The alternate centre uses the existing mass plane from 1753409 task 7. Each view has its own gas profile, force planes, projected beam and measured annuli. We used M/L = 0.3, 11 arcsec log-density smoothing and 8 km/s isothermal sound speed. Each halo family samples nine assignments.

The [initial states](products/states.csv) all have positive squared rotation speed after pressure support. This check ran zero evolution steps. The gradient diagnostic is the radial derivative of squared specific angular momentum divided by radius cubed. Negative values flag a local reversal. They do not measure an instability growth rate in the forced, damped tracer experiment.

| Family | States | Smallest speed squared over 64–210 arcsec | Smallest over 110–165 arcsec | Reversal anywhere | Reversal over 110–165 arcsec |
|---|---:|---:|---:|---:|---:|
| QUMOND | 10 | 522.61 | 1112.95 | 2 | 0 |
| NFW | 90 | 562.49 | 949.63 | 21 | 0 |
| DC14 | 90 | 82.67 | 433.54 | 53 | 2 |

Squared speeds are in (km/s)². Both reversals within the comparison interval occur at the Iorio centre with dc = −0.11 and ds = 0 or +0.15. At 210 arcsec the largest pressure correction reaches 91.55% of the gravity term. Keep these states identifiable in the sensitivity analysis. The extended domain could affect the measured rings at late times.

The six-ring norm of the robust H I dipole varies from 1.355 to 1.463 across P3 orientations and drops to 0.577 at the alternate centre. The difference in centre is a larger effect on this statistic than the tested ±2° orientation offsets. No observed velocities enter this calculation.
