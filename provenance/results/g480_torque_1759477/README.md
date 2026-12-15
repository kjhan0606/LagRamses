# Initial lattice moments for Group 480

Grammar 1759477 at 04f23db1 reads the [L11 acceleration probe](../g480_force_1759063/README.md) and the [membership labels](../g480_members_1758840/README.md). Parent membership comes from the low-resolution halo at z = 0. These fields describe the initial epoch at z = 49. The [calculation](../../tools/g480_torque.py) uses equal masses and unwrapped, undisplaced lattice positions q in box units. Every region has its own centroid. Compute the mean of (q − mean q) crossed with the acceleration g or the pre-kick velocity u. The angle between these two vectors is invariant under a uniform change of either field. Each vector has its own code units. The velocity moment is a spin proxy. The use of lattice coordinates omits the displacement contribution to the physical lever arm.

At fixed particle resolution compare the mean products at L8, L9 and L10 block centres. At each block size form the cross product after averaging positions and fields over the block. The difference between L8 and L10 also follows by summing the internal moments of the L8 parents. The script verifies this identity and tests translations across a box boundary, isotropic dilation and rigid rotation.

## Bound from unresolved accelerations

For w initial sites per L10 block edge at level L, the mean squared distance to a block centre in box units is 3(w²−1)/(12 × 2^(2L)). The stored second moment of acceleration minus the squared block mean gives the within-block variance. Cauchy–Schwarz bounds the missing specific torque norm by the product of the two RMS values over the region. The arcsine of this bound divided by the L10 torque magnitude limits the angular shift. This bound applies only to compression of the sampled accelerations. It excludes errors from force discretization, initial phases or particle displacements. No analogous bound is available for velocity because its second moment was not saved.

## Results at L11

| Parent selection | L10 torque to velocity moment (degrees) | Torque direction change from L8 to L10 (degrees) | L10 unresolved angular bound (degrees) |
|---|---:|---:|---:|
| All five virial spheres, intersection | 2.3382 | 0.00524 | 0.6608 |
| Any virial sphere | 2.3114 | 0.00447 | 0.6440 |
| Any inner sphere | 0.8262 | 0.01478 | 0.4862 |
| Full trace | 5.8701 | 0.00312 | 0.9480 |

The direction changes little with block size within this single realization. The angle between the two moments depends on the selected mass region. These are overlapping sets. The [measurements](moments.csv) cannot establish convergence across particle resolutions, the orientation of an evolved disc or a preference for a gravity law. Job 1759489 requests the paired comparison after the L12 probe 1759091.
