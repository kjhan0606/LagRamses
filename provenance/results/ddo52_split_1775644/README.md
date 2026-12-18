# What causes the local force change at the DDO 52 refinement boundary?

Grammar 1775644 checked both maps at both spacings, with the last
refinement ending at 3.5 kpc along x or y. We verified containment
of every fine leaf in its parent and exact agreement of the volumes.
The same compiled solver and input mass distributions reproduce
[the earlier changes](../ddo52_edge_1775604/) in the largest directional
deviation, median-based speed, and contrasts against 18 prescribed
haloes per map and orientation.

The columns describe consecutive changes along one specified path.

1. **Density.** Average the full baryonic source onto the restricted
   tree. Give all children the density of their parent and solve on
   the original wide tree. Both stars and gas enter this operation.
2. **Sampling.** Average the resulting Cartesian accelerations by
   volume onto the restricted tree and interpolate at its cell centres.
3. **Operator.** Recompute the potential and force on the restricted
   tree for the same piecewise constant source. Compare with step 2.
   This term includes solving, differentiating and forming the QUMOND
   source on a different grid. It does not isolate a stencil defect.

The signed increments telescope. They depend on the path and can
cancel. Each rays table selects the direction of maximum absolute
total change per ring and field. It gives signed changes along that
one ray in units of the original median acceleration. Distance is the
absolute coordinate along the selected axis minus 3.5 kpc. Speed
columns use all 4096 directions and the initial ring speed as denominator.
The models tables report changes in the QUMOND minus halo contrast in dex.

## Largest directional QUMOND change at 125 pc

On the robust map the 72 arcsec ring passes 16.3 pc outside the x
boundary at the selected angle of 12.04 degrees. Values below use
the same map, ring and aperture for each row.

| Change | Acceleration along this ray (%) | Ring speed (%) |
|---|---:|---:|
| Density | +7.9495 | +0.31579 |
| Sampling | +1.6162 | +0.01861 |
| Operator | +0.8526 | −0.00251 |
| Total | +10.4183 | +0.33190 |

The contribution from density averaging dominates this particular
ray. The largest operator contribution among the selected QUMOND
directions at 125 pc is 1.7283 per cent. This is not a bound over
all angles. The maximum absolute change in the three-ring difference
from NFW is 0.00446 dex. The density term alone reaches 0.00584 dex
across the tested scenarios. Avoid interpreting small net changes as
evidence that all contributions are small. See the independent
[uniform-grid comparison](../ddo52_padding_1775651/). The calculation
uses fixed sources and no observed rotation velocities. Input hashes
refer to the original run directory on Grammar.
