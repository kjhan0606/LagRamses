# Baryon and CDM velocities in the initial Group 434 zoom

Grammar job 1803498 read the completed ΛCDM branch of revised IC job 1802010. All 2,196 traced parent cells contain all 4,096 level-12 children. The sample consists of 8,994,816 equal-volume cells at redshift 99 in the traced region, excluding the surrounding refinement padding. The 16,777,216 registered base noise samples agreed exactly with the parent realization. The independent baryon-only IC writer was still running when the velocity measurements finished.

We subtract the CDM peculiar velocity from the baryon peculiar velocity in the same cell. Its vector average is (−0.09696, −0.06337, +0.34338) km/s on the finest grid. Squaring the length of that vector and adding the mean-square residual about the vector mean recovers the direct mean of the squared relative speeds. We check the identity independently at both levels.

| Quantity (km/s) | Level 8 | Level 12 |
| --- | ---: | ---: |
| Magnitude of the mean relative velocity | 0.36239 | 0.36239 |
| RMS relative speed, including bulk motion | 0.48352 | 0.48772 |
| RMS about the mean relative velocity | 0.32011 | 0.32642 |
| 10th, 50th and 90th percentiles of relative speed | 0.370, 0.467, 0.595 | 0.363, 0.472, 0.605 |

The regional bulk motion supplies 55.2% of the finest-level mean-square relative speed. Agreement of the bulk vectors measures the common long-wavelength flow when volume-averaged over the same traced parents. The two grids have different small-scale content. The initial cell velocities do not establish star formation, an evolved halo particle count or a rotation curve.

The first common-epoch analysis (Grammar 1803499) depends on the ΛCDM checkpoint job 1803417, which requires the QUMOND checkpoint 1803416. It compares the initial and later gas masses in the same 2,196 parent-cell volumes. The domain, phases and transfer functions are fixed in the new IC run. The QUMOND input uses the project's phenomenological baryon-only GR transfer. The growth comparison has no CDM relative velocity in that branch.
