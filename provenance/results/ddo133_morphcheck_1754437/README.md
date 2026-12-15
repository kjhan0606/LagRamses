# DDO 133 tracer morphology versus the input H I maps

Grammar 1754437 used d91af77. We compare surface density before examining observed velocities. We evolve initially axisymmetric gas in a fixed potential derived in part from the robust H I map. This tests whether the gas response resembles a source of its own imposed field. The two reductions share visibilities and neither supplies an independent test of gravity.

We interpolate the polar density onto a 1 arcsec grid in the disc plane, wrap the azimuthal interpolation, set the exterior of the 64–210 arcsec annulus to zero, and convolve with the elliptical Gaussian beam of each reduction in disc coordinates. A constant gas-to-H I factor cancels in the normalized coefficients. We assume P3, PA 20°, a 5 Myr linear ramp, a common pattern speed and closed boundaries. The reduction mask, correlated errors and emission outside the simulation domain are not modelled. The initial pressure profile already depends on the observed beam.

For each [input map](../ddo133_parity_1754407/products/density.csv) we compare six complex annular coefficients per mode. The [score](products/scores.csv) is the unweighted Euclidean residual divided by the corresponding initial residual, for modes 1–5 together or separately by parity. The even forcing control gives zero odd density coefficients within 1e−10. For full forcing, QUMOND minimizes the combined residual at 90 Myr (natural) and 110 Myr (robust), but its even modes prefer 60 Myr. The assigned DC14 halo reaches its lowest combined residual at 120 Myr, the final sample. The [extended comparison](../ddo133_morphlong_1754458/) tests later epochs and edge sensitivity.

[Predicted coefficients](products/coeff.csv)
