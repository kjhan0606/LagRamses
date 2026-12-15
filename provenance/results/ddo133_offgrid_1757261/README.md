# DDO 133 off-grid gas response

Grammar 1757261 at f64d5d96 used the [paired injection procedure](../ddo133_quadnoise_1754679/README.md) with two new ages and two additional halo configurations. At 32.5 and 87.5 Myr, both halfway between candidates on the 5 Myr grid, the velocities come directly from the isothermal annulus integration. Output sampling every 2.5 Myr leaves the integration step unchanged. For both centre choices and both beam weightings the QUMOND and spherical reference coefficients at all twelve original epochs and their noisy 60 Myr coefficients must agree with the earlier experiment within 1e-8 km/s. The integrator checks positivity and mass and angular momentum residuals below 1e-11 at each sample.

All halos share the fitted mean radial force. The two-zone quadrupole minimizes the difference from the QUMOND force harmonic at fixed centre with density contrast capped at 0.30. The three-zone twist uses contrast 0.15 in each zone and complex phases of 0, 60 and 120 degrees, chosen independently of the target harmonic. These are constructed density profiles. Their cosmological frequencies are unknown.

The [held coefficients](products/held.npz) contain the two test ages for four sources, two centres, two weightings and 144 correlated noise placements. No new candidate templates are exported. Beam, noise patches, baryonic maps and gas assumptions are shared with the earlier trials. The galaxy's measured rotation curve remains withheld.

[Density coefficients](products/fits.csv)
