# DDO 133 annular contrast with unconstrained inner and outer tides

Grammar 1755298, cc9fcd7. Across nine deprojections, reducing the norm of the planar m=2 discrepancy to 10% of its original value requires a peak **annular** density contrast of 0.5018–0.5260. The 5% and 1% tolerances require 0.5780–0.6141 and 0.6867–0.7255 respectively. Each interval encloses the nine minima. The largest gap between a necessary contrast and an attainable contrast for any one case is below 0.00073.

## Scope

The discrepancy stacks the complex radial and tangential m=2 terms of QUMOND minus Newtonian baryons at 147 radii (1.086–3.563 kpc). The spherical mean density is constant in each shell and matches the prescribed mean force. The angular density factor is 1 + sin²θ Re[c(s) exp(2iφ)]. We minimize the essential supremum of |c(s)| within the annulus. For example, 0.5 means equatorial extrema of 1.5 and 0.5 times the shell mean. The axis ratio of a halo cannot be read directly from this number.

The lower bound allows arbitrary measurable radial changes in c and independent complex interior and exterior moments. The upper bound uses 146 constant values and fits both moments. In the [finite core and tail convention](../ddo133_finite_halo_1754955/README.md), their largest contrasts are 0.698 and 0.238 rounded up. All constructed densities are positive. Unlike the [common cap](../ddo133_contrast_bound_1755289/README.md), this objective excludes both end regions.

## Checking the continuous bound

The saved vector consists of w (294 complex entries), c (146) and two tide coefficients. Use the normalized b and full response matrix from the [fixed partition archive](../ddo133_contrast_bound_1755289/products/certificates.npz). Project out the first and last columns T. For unit w perpendicular to T and residual tolerance t, the numerator Re(w†b) − t is at most the peak annular contrast times the integral of the absolute projected kernel.

Within a shell, put u = log s. The source mass per du is proportional to s³. For field points interior to the shell the kernel scales as s⁻³ and for exterior points as s². The projected response per du therefore takes the form a + b′ exp(5u). Recover a and b′ by separating the integrated column at the shell boundary. The modulus is convex in exp(5u), so a secant gives an upper bound on its integral. Splitting into 64 equal log intervals and integrating the secants gives the denominator used for continuous_lower. Coarser results are included as checks. This is a floating-point bound conditional on the supplied forces, not an interval-arithmetic proof of field accuracy.

The calculation neither establishes equilibrium nor assigns a cosmological probability. Different vertical harmonics, changes to the monopole or the baryon maps, and numerical errors in the input gravity may alter the required contrasts. The nine geometries describe one galaxy. No measured velocities enter.

[Per-view bounds](products/contrast.csv) · [Witnesses](products/witness.npz)
