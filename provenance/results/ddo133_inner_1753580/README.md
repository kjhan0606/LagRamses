# Sensitivity of the outer DDO 133 bend to interior velocities

Grammar job 1753580 used [revision a6076e0](https://github.com/kjhan0606/LagRamses/tree/a6076e0a856e345187013a8e81142156c7955ee0)
and the [interior perturbation design](../ddo133_mass_design/inner.md).
The [velocity archive](../ddo133_velocity_1753559/README.md) contains
the speed vectors and unnormalized response coefficients. We varied
one model at a time. The impulse is an illustrative velocity field
with no claim about gas motion in the observed galaxy.

For a flat rotation curve the contribution from inside 1.85 kpc
to the fitted speed at 110 arcsec spans 41.3 to 42.9 per cent with
the robust beam and 43.6 to 46.4 per cent with the natural beam.
At 121 arcsec the corresponding ranges fall to 1.2 to 1.3 and
7.8 to 9.1 per cent. The [ratios](../ddo133_response_1753579/products/inner.csv)
refer to signed first harmonic response. The ratios do not measure
the fraction of the flux.

On the fine grid with the natural beam and M/L 0.5, we changed the
QUMOND prediction by adding a constant tangential speed inside
a fixed radius. The table reports the smallest absolute amplitude
among 144 matched pairs per halo family. The final column gives
the largest absolute difference over the four outer bends at the
same amplitude for the same pair.

| Cut (kpc) | Halo | Added speed (km/s) | Remaining difference (dex) |
| --- | --- | ---: | ---: |
| 1.78 | NFW  | +3.022 | 0.005630 |
| 1.78 | DC14 | +1.296 | 0.004088 |
| 1.85 | NFW  | +1.840 | 0.005529 |
| 1.85 | DC14 | +0.789 | 0.004045 |

At 1.85 kpc a change of at most 1 km/s in QUMOND matched the
selected DC14 bend in nine of 144 pairs. Changing only the DC14
prediction achieved a match in 62 pairs. Neither change matched
the NFW bend at the same threshold. The pairs share inputs and
carry no probability weights.

The [inversion table](products/sensitivity.csv) lists counts
within 1, 5, and 10 km/s. The table preserves the sign of the smallest shift.
The initial difference subtracts the unchanged bend from the bend
of the model receiving the offset. The joint difference at the
minimum shift can exceed the smallest joint difference among
all successful inversions. The source IDs index the
[source list](../ddo133_response_1753579/products/sources.csv).
