# DDO 133 orientation and twist controls at matched ages

Grammar 1757302 at 04fedc02 uses the [same isothermal evolution and synthetic spectral fits](../ddo133_offgrid_1757261/README.md) for 17 inputs. The QUMOND, spherical, fitted two-zone and earlier twist trials must reproduce every previous noisy coefficient within 1e-8 km/s. The one-zone and four-zone fitted halos provide same-age controls for the original template family.

The twelve other profiles have equal density contrast 0.15 in three successive zones. The density perturbation is proportional to sin²(theta) times Re[c exp(2i phi)]. For middle-zone axis a and radial step s use c = 0.15 exp(−2i alpha) with alpha = a−s, a, a+s. The script verifies the density maximum and checks the constant-angle field against the one-zone solution. The axes are in the simulation disc plane and are periodic modulo 180 degrees.

| Parameter | Values in degrees |
|---|---|
| Middle-zone axis a | −30, 15, 60, 105 |
| Step s | −30, 0, 30 |

The earlier twist has a = −30 and s = −30. All profiles share the same monopole. They follow the imposed rotating pattern and a common ramp. Changing the axes holds the halo density contrast fixed. The resulting force amplitude can change through cancellation across radii. This finite grid supplies neither a distribution of real halo orientations nor a collisionless equilibrium.

Only noisy fits at 32.5 and 87.5 Myr are exported for each centre, weighting and noise placement. Neither age is on the 5 Myr candidate grid. The observed galaxy rotation curve is withheld.

[Density inputs](products/fits.csv) · [Synthetic fits](products/held.npz)
