# Testing the DDO 52 fit between the nine input radii

Grammar 1755431 at 913a276. We kept the target at nine radii from 36 to 108 arcsec, with spacing 9 arcsec. The [original fits](../ddo52_contrast_bound_1755402/products/bounds.csv) left a 1% tolerance undecided with eight constant coefficients. Here we split each shell into nine parts. Tying their contrasts reproduces the original force columns to 1e-11. All 24 combinations have feasible fits when the contrasts vary. The angular mean density is either unchanged within each broad shell (mean_step 9) or rematched at 1 arcsec intervals (mean_step 1). The continuous lower bound uses a dual vector with zeros at the unscored radii.

At 125 pc spacing and mean_step 9 the 10% robust-map fit requires 0.3020–0.3025 contrast. Fitting all 73 radii with their own normalization and mean profile gives 0.2937–0.2942. A relative norm on a subset need not decrease when the sample is reduced.

For the 1% fits, the residual norm at the other 64 radii divided by their own target norm reaches 3.17% (natural) and 2.73% (robust). These values describe the constructed solutions, not a lower bound on interpolation errors. With mean_step 1, the intervening QUMOND mean field also enters the fit. None of the interpolated radii are new observations.

[All transfers](products/profiles.csv) · [Witnesses](products/witness.npz)
