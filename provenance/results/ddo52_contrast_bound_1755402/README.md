# Transferring the DDO 133 annular contrast test to DDO 52

Grammar 1755402 at 87056f3. We retained the [36–108 arcsec interval](../ddo52_disc_map_20261203/README.md), M/L 0.5 and the two gas maps. The periodic 64 kpc box used 256³ and 512³ uniform cells. The generalized solver reproduced the DDO 133 reference bounds and residual to 1e-10. Mean radial forces for both laws reproduced the [earlier DDO 52 profiles](../ddo52_mean_response_1753906/radial.csv) at all 12 radii. This calculation uses no observed speeds. DDO 52 has [previously been scored](../ddo52_score_1662465/README.md), so this is a cross-galaxy method check.

For the 73 model radii at 1 arcsec intervals the required peak annular density contrast at 10% relative m=2 error is as follows. The [free-tide definition](../ddo133_free_contrast_1755298/README.md) applies to the complex planar excess forces. It places no contrast cap on the central or outer regions.

| Gas weighting | 250 pc | 125 pc |
|---|---:|---:|
| Natural | 0.2009–0.2014 | 0.2306–0.2311 |
| Robust | 0.2481–0.2485 | 0.2937–0.2942 |

At the same 125 pc spacing, box size and M/L, the [DDO 133 wide-grid minima](../ddo133_map_contrast_1755337/products/summary.csv) span 0.4289–0.5945. The two galaxies have different radial intervals, stellar prescriptions and angular resolutions. DDO 52 uses circular stellar light. The 1 arcsec spacing oversamples both the beam and the field grid. Neither this difference nor the grid drift supplies a population inference or a test of equilibrium. The 30% threshold is sensitive to radial sampling in the robust map.

[All bounds](products/bounds.csv) · [Certificates](products/witness.npz) · [Nine-radius follow-up](../ddo52_subshell_1755431/README.md)
