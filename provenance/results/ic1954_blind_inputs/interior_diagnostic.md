# IC 1954 interior sampling diagnostic

The outer coverage rule failed in the intensity images. The initial
coverage log of Grammar 1775038 showed 11, 11, 11, 11, 9, 5 and 0
common opposing pairs at 40 to 136 arcsec in steps of 16 arcsec.
After seeing these coverage counts we added an exploratory comparison
of 40, 56, 72, 88 and 104 arcsec with the original 40, 72 and 104.
Both use the same nine pairs. The geometry perturbations determine
which directions have support. Only the four nominal combinations
of centre and orientation supply mass models.

For each template pair take the vector of differences in speeds
inferred from the mean inward acceleration. Subtract the best
constant and slope in radius by generalized least squares. Let d
be the norm of the residual whitened by the correlation matrix C,
where C_ij = rho^|i-j| on the five-point grid. We use rho = 0 and
0.5 as scenarios. The three-point submatrix has adjacent correlation
rho². These are hypothetical errors, with no measured data cubes.
The alternative calculation takes second differences H and uses
the covariance H C H^T, including the shared measurements.

At one-sided size 0.05 the Gaussian power for an oracle that knows
the two profiles and their direction of separation is
Phi(d/sigma - Phi_inverse(0.95)). Sigma is the assumed common
per-radius error in km/s. A feasible close pair sets an upper bound
on worst-case power within its stated scope. The numerical search
cannot establish that more similar pairs are absent. The comparison
allows an affine difference in speed. Pressure, streaming motions,
beam convolution, finite thickness uncertainty and errors in the
deprojection can change the result.

Use the 512³ profiles and the registered stellar-to-halo and concentration
bounds. The pooled search permits different image geometries and CO
conversions. The common-geometry search shares centre and orientation,
while the identical-source search also shares CO normalization. The
nominal identical-source search fixes CO at the nominal value.
Each scope includes all four choices of geometry and one physical
halo across all radii. The separate grid check uses nine discrete
halo combinations, nominal CO and 256³ versus 512³. Changes between
two meshes do not bound the continuum error.
