# Fixed-source gravity refinement in DDO 133

The P3 map at position angle 20 degrees uses extended light at M/L 0.3 and robust H I (task 5). Both solves use the periodic 32 kpc box, vertically integrated exponential layers and the same discrete Poisson, fourth-order gradient and centred divergence as the [uniform reference](../../tools/analyze_qumond_spherical_reference.py). The new implementation uses SciPy FFTs and evaluates gradients and divergence in eight-plane blocks. Only the central 10 kpc in the midplane survives in the high-resolution force product. This work does not validate adaptive mesh boundaries.

The 125 pc grid combines four 62.5 pc pixels, the 62.5 pc grid retains each pixel and the 31.25 pc grid assigns equal mass to four subpixels. The tracer is already beam-smoothed. Refinement tests the force solver and discretization of a piecewise constant surface map. It supplies no new angular information. The nonlinear tracer inherits the same halo offsets and pressure slope as the [corrected short run](../ddo133_tracer_1754110/README.md).

The comparison uses the six complex third-harmonic differences QUMOND minus DC14, and separately the four interior rings. At fixed gas resolution the ratio column divides the 62.5 to 31.25 pc vector change by the 125 to 62.5 pc vector change. Only the unpadded 1 arcsec radial step has all three gravity grids. The padded and 0.5 arcsec cases compare the two finer gravity grids. The measurements are intrinsic to a finite annulus with prescribed gravity. They exclude beam mixing and target velocity data.

## Operator checks

Grammar 1754150 (6c6339c) checked a random asymmetric 32³ density against the original periodic Poisson operator and fourth-order gradient over the whole box, including block boundaries. Each subdivided map reproduced the original pixel masses exactly when recombined. Maximum force differences normalized to the largest absolute archived component reached 4.41e-15 and 1.69e-14 for Newtonian and QUMOND fields at 256³, and 1.09e-14 and 3.21e-14 at 512³. These [checks](products/checks.csv) verify implementation agreement at the same resolution. They give no estimate of physical accuracy at 1024³.

The 64 arcsec inner boundary failed the time integration stability check near 90.22 Myr even after step bisection in 1754144. We kept it outside the comparison. The reference uses the original six configurations including the 76 and 88 arcsec inner boundaries. The boundary sensitivity of this reduced set still requires assessment.
