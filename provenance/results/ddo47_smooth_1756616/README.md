# Smooth halo forecasts for DDO 47

Grammar 1756616 ran a9cb117c in 6 s. The [ring predictions](products/rings.csv) use both H I weightings and no resolved observed velocities. The [summary](products/summary.csv) compares the maximum absolute projected speed difference from QUMOND with one common halo per disc setting. The search covers ±0.20 dex in M200 around the stellar assignment and ±0.10 dex in concentration at each mass.

The smooth model multiplies NFW enclosed dark mass by [tanh(r/rc)/tanh(R200/rc)]^n. We adapt [Read et al., equations 18–21](https://arxiv.org/pdf/1601.05821#page=7) to conserve mass at R200. The size model uses 1.75 projected stellar half-mass radii for the 1.37 kpc exponential disc and varies n from zero to one. The free model fixes n at one and varies rc from 0.05 to 20 kpc. This tests shape freedom without imposing a star formation history. At fixed mass and concentration, bisection balances the signed extrema or returns a boundary because each speed decreases with the fitted parameter.

At 37.4 degrees, V-band M/L one and 512³, fitting just the two endpoints and fitting all seven rings select identical parameters on the 81 × 81 grid. The middle five radii provide an interpolation check on previously examined model profiles. They are correlated and cannot supply independent observational validation.

| Model | Peak over seven (km/s) | Peak over middle five (km/s) | Bend gap NA / R (dex) |
| --- | ---: | ---: | ---: |
| NFW | 3.187 | 2.504 | 0.02159 / 0.02473 |
| Size, 4.024 kpc | 1.541 | 1.189 | 0.00576 / 0.00897 |
| Free, 4.725 kpc | 1.324 | 1.082 | 0.00563 / 0.00883 |

The bend gap subtracts the mean endpoint log acceleration difference from the middle difference (QUMOND minus halo). Both smooth fits reproduce the 41 × 41 results. The free solution lies at both upper limits. The [piecewise example](../ddo47_energy_1756602/README.md) at the same mass and concentration reaches 0.466 km/s with a different profile. Neither family establishes a universal limit.
