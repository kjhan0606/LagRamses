# NGC 1744 opposite-sector gravity on matched sampled haloes

## Paired particle meshes

Grammar 1760467 at d4557f97 used the [same twelve draws](../g480_cic_1760433/README.md) from the photometric case A NFW halo at L12 particle mass. The [solver](../../tools/g480_pm.py) deposits each truncated particle sample by cloud in cell, suppresses the spatial mean and solves the periodic seven-point Poisson equation in Fourier space. Take the four-point centred derivative and interpolate back by cloud in cell. The lagRamses build uses these interior stencils in patch/cuRamses/force_fine.kjhan.f90 at 9caad937. The calculation here is a uniform-grid Python reference. It omits adaptive boundaries, time evolution and material beyond the sampling cut of about 15.8 kpc. A discrete plane wave checks potential normalization and gradient. A centred point source checks the inward sign and reflection symmetry.

The [132 accelerations](g480_pm_1760467/rays.csv) per field use six radii and 11 opposing pairs. Columns alternate the two sides for each offset. Compute [opposing bends](g480_pm_1760467/bends.csv) by averaging the signed differences and subtracting log-radius interpolation of the outer and inner points. A perfectly smooth spherical halo gives zero. Each realization has fixed particles and rays across three levels. The base period is about 36.25 kpc with 64, 128 and 256 cells per side. The wide period is 1.5 times as large at fixed cell width. The aligned calculation places the centre at a cell corner. The base and wide calculations share a random nested phase.

[Changes across twelve realizations](g480_pm_1760467/changes.csv) are RMS accelerations in units of 10⁻¹³ m s⁻². No common gain was removed.

| Change | 152″ | 168″ |
|---|---:|---:|
| L16 to L17 | 0.5125 | 0.3808 |
| L17 to L18 | 0.7534 | 0.5875 |
| L17 to L18, wide | 0.7534 | 0.5876 |
| Phase at L17 | 0.1928 | 0.1525 |
| Phase at L18 | 0.1798 | 0.3206 |
| Period at L18 | 0.000525 | 0.000501 |

The L18 bend RMS itself is 1.869 and 1.470 in these units. Finer meshes resolve particle fluctuations. The differences grow over this sequence at fixed mass. The period comparison does not restore the omitted mass. There is no evidence of convergence to the smooth halo here.

## Two-dimensional separation

[Grammar 1760484](g480_joint_1760484/distances.csv) used [archived fields](g480_joint_1760484/signals.csv) with the [same apertures](../../tools/g480_joint.py). All distances below use 10⁻¹³ m s⁻². In the paired test compute the distance from zero to the convex hull of QUMOND minus control on identical baryon maps. A positive value means one linear combination orders every matched pair. In the free test independently vary the baryon maps on the two sides and compute the distance between the resulting convex hulls. A positive value would permit one common separating threshold. A zero distance excludes strict affine separation over these choices. It need not mean two individual predictions coincide. [Mixtures](g480_joint_1760484/mixtures.csv) give explicit intersections. Indices are zero-based in signals.csv. For sampled haloes the inner index runs over twelve trials per map.

| Control | Paired | Free | Minimum norm of any matched difference |
|---|---:|---:|---:|
| Empirical RAR on radial baryonic acceleration | 0 | 0 | 0.450 |
| Local vector projection | 0.363 | 0 | 0.598 |
| Smooth spherical NFW | 2.572 | 0 | 2.572 |
| Sampled halo L16 | 0.449 | 0 | 0.508 |
| Sampled halo L17 | 0.591 | 0 | 0.957 |
| Sampled halo L18 | 0 | 0 | 0.421 |

Use all 32 baryonic variants for smooth controls. The [empirical relation](../../tools/ngc2403_cpu512_radial_holdout.py) acts on each radial sample before averaging. The [local vector prescription](../../tools/ddo52_vector_response.py) instead uses the in-plane magnitude and projects the boosted vector onto the radius. Both differ from solving the field equation. The smooth NFW contribution cancels under opposite subtraction. For sampled haloes add the simulated dark matter contrast to that smooth control. Use only the 24 variants in A through C because they share the case A halo mass. The NFW base differences reproduce the [earlier table](../g480_shot_1760415/noise.csv). No measured velocities enter.

## Sensitivity to the photometric intervention

[Omissions](g480_omit_1760491/omissions.csv) in Grammar 1760491 are exploratory. In the L18 base and wide cases, removing trial 4 or trial 11 individually restores positive paired distance. So does omitting the mean-fill plus-sky variant or removing case B. The aligned L18 grid has a small positive distance of 0.0235. Thus the L18 zero is sensitive to individual draws, mesh phase and photometry. These are repeated particle samplings of one spherical profile. They cannot give a cosmological frequency for sign reversals.

In [case B](../../tools/ngc1744_centres.py) the P3 stellar origin is artificially translated onto the H I centre. In A and C the [source construction](../../tools/ngc1744_source.py) preserves sky coordinates at fixed total stellar mass. The test below restricts both model families to A and C to isolate the effect of translation. D has a separate mass normalization. This is an exploratory restriction after inspecting the broader test.

[Grammar 1760504](g480_frames_1760504/frames.csv) reports the following distances on the A and C subset. Units remain 10⁻¹³ m s⁻². The last column subtracts the largest control prediction from the smallest QUMOND prediction for the first coordinate alone. A negative value indicates that the specified positive ordering fails.

| Control | Paired | Free | 152″ alone |
|---|---:|---:|---:|
| Empirical RAR | 2.833 | 0 | −0.980 |
| Local vector | 0.947 | 0 | −4.523 |
| Smooth NFW | 15.100 | 13.713 | 13.319 |
| All 108 sampled fields | 11.431 | 10.038 | 9.643 |

Preserving the sky positions gives a positive free distance from the sampled spherical control even using the 152″ coordinate alone. Adding 168″ increases the distance from 9.643 to 10.038. The empirical RAR and local vector controls still overlap QUMOND in the convex-hull test. Thus the positive separation from a spherical halo has limited specificity to the QUMOND field equation. These are distances between simulated sets, without a noise metric or out-of-sample classification.

The [raw-frame acceleration check](../ngc1744_sky_1751511/products/ray_matching.csv) does not yield a 0.05 dex match for either triple. Keep these results as a numerical and photometric test. An observational threshold requires independent registration constraints, actual halo asymmetries, gas response, projection, beam and measurement errors. No measured velocity, evolved zoom or claim of a preferred gravity law follows here.

Run sha256sum -c artifacts.sha256 in each archived subdirectory. The parent manifests refer to original run locations or their extracted revision files.
