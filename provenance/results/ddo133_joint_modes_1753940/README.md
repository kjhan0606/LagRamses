# Joint recovery of first and third line-of-sight harmonics in DDO 133

Following the [Astra review](../astra63_mean_force_20261215/README.md), Grammar 1753940 used only the positive robust H I integrated intensity, geometry and beam metadata from the [earlier projection test](../ddo133_weights_1753429/README.md). No observed velocity enters. The original input hashes and local product hashes passed. [Summary](products/summary.csv) · [Estimator](../../tools/ddo133_joint_modes.py)

For each geometry and beam the transfer matrix A maps intrinsic line-of-sight cosine and sine coefficients at six radii to the corresponding coefficients measured after smoothing. Blocks are cosine 1, sine 1, cosine 3 and sine 3. Each block contains 110 to 165 arcsec at 11 arcsec intervals. Piecewise linear interpolation holds endpoint values constant outside the rings. The beam acts on brightness and brightness times velocity separately before division. Each fit uses 256 uniform azimuths. The unblurred angular design reproduces the identity. A synthetic sum of first and third harmonics with a constant systemic offset passes direct projection and inversion tests.

For independent unit variance errors in the 24 measured coefficients, the propagated covariance is A inverse times its transpose. The table reports ranges over four geometries. No measured noise model enters.

| Beam on robust brightness | Largest recovered third-harmonic standard deviation | Largest absolute correlation between recovered first and third modes | Spectral norm of third-to-first leakage |
|---|---:|---:|---:|
| Robust | 2.62 to 2.70 | 0.335 to 0.362 | 0.062 to 0.0755 |
| Natural | 12.21 to 13.56 | 0.614 to 0.735 | 0.073 to 0.092 |

The supplied robust map already contains a restoring beam. Both rows describe synthetic smoothing. The summary also includes differential smoothing and uniform tracer controls. The edge matrix maps four extra first-harmonic coefficients to recovered coefficients. Each boundary perturbation rises linearly from zero at an endpoint to unity 11 arcsec outside the fitting interval and stays constant farther out. The reported edge norm uses the third-mode rows.

A raw first harmonic can include signal from the proposed held-out third harmonic. A future test must account for the joint covariance and excluded radii, with independent information on the gas response. A successful noiseless inversion of a finite basis cannot resolve the [streaming degeneracy](../sparc_transfer_1753861/README.md) or establish gravity-model discrimination.
