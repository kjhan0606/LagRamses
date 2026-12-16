# DDO 154 radial gas thickness at fixed mean height

Grammar 1763313 at c432b3e7. Hold the tabulated stellar light and H I surface densities fixed at the [three stellar normalizations](../ddjointmass_1763220/README.md). The illustrative exponential gas scale height in kpc is h(R) = 0.20 + 0.45 R²/(R² + 9) for R in kpc. This smooth test profile was chosen to stay between the prior constant heights. It is independent of velocity data and has no hydrostatic calibration. Compare to a constant height equal to the gas-mass-weighted mean of h, which also matches mean absolute vertical position for an exponential layer.

The [solver](../../tools/ddflare.py) integrates the vertical density analytically over cell boundaries. Check each column, total mass and grid-weighted mean height. Double the integration order for the continuum radial mean. Replay both earlier fixed heights with the SPARC stellar mass on the 1024 mesh. Solve the Newtonian equation, form the divergence of the modified Newtonian field, and solve the second Poisson equation on a 64 kpc periodic grid with reflection symmetry. These are static reference solutions. They do not validate the adaptive cosmological solver.

The [forces](forces.csv) give circular speeds in km/s at twelve radii. The [effects](effects.csv) report flared minus fixed speed over seven radii from 120 to 300 arcsec. The [resolution check](summary.csv) compares this difference on 512 and 1024 meshes. Shared grid errors can cancel in that difference.

Grammar 1763313 at c432b3e7 reproduces both constant-height controls and finds a gas-weighted mean of 0.454936 kpc. The discretized flaring average is 0.454930 kpc at 1024. The gas mass there is 3.19438 × 10⁸ solar masses for both shapes. The surface-density check requires column normalization to 10⁻¹².

| Mass scale | Newtonian baryons RMS | QUMOND RMS | QUMOND peak | QUMOND mesh change RMS |
| --- | ---: | ---: | ---: | ---: |
| SPARC | 0.345 | 0.613 | 0.915 | 0.015 |
| KINGFISH | 0.373 | 0.658 | 1.030 | 0.017 |
| Zhang | 0.379 | 0.667 | 1.054 | 0.017 |

All speeds are in km/s. The sign of each change agrees between meshes at every fitted ring. The Newtonian column gives only the baryonic contribution. Halo response, gas pressure changes, projection and measured velocity noise do not enter this field comparison.

Verify with `sha256sum -c artifacts.sha256`.
