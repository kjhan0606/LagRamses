# DDO 154 photometry-based halo reference

We set the DDO 154 spherical NFW halo independently of its rotation speeds. The two stellar mass anchors at 4.04 Mpc are 2.65 × 10⁷ solar masses from the SPARC luminosity with M/L = 0.5 at 3.6 μm, and 9.96 × 10⁶ solar masses after rescaling the Zhang et al. photometric mass quoted by Read et al. from 3.70 to 4.04 Mpc. Both anchors are treated on the Chabrier scale for this comparison. Zhang et al. use the Chabrier IMF explicitly. The SPARC M/L is a fixed population assumption. Read et al. identify DDO 154 as unusually gas-rich. Their kinematically fitted halo parameters are excluded from these predictions. [SPARC catalogue](https://astroweb.case.edu/SPARC/) · [Zhang et al. photometry](https://doi.org/10.1088/0004-6256/143/2/47) · [Read et al. Table 2 and Section 6.4](https://arxiv.org/html/1607.03127)

We invert the Moster et al. central-galaxy relation at redshift zero and apply the Klypin et al. WMAP7 mass-selected concentration relation. The inferred halo mass is a collisionless total-matter-equivalent mass inside the sphere enclosing 200 times the critical density. To calculate the dark-only force we multiply the enclosed NFW mass by 1 − 0.046/0.272 and then add the Newtonian disc force in squared speed. Both halo anchors use the same SPARC mass model with stellar M/L = 0.5 for the disc force. The lower anchor changes the population-based halo assignment without changing the baryon force in this sensitivity test. The population relation is being extended to low stellar masses, where abundance matching and gas richness affect its interpretation. [Moster et al. relation](https://arxiv.org/html/1205.5807) · [Klypin et al. Table A5](https://arxiv.org/pdf/1411.4001#page=19)

| Anchor | Nominal total-equivalent halo mass (10¹⁰ solar masses) | Nominal concentration | Speed at 5.92 kpc (km/s) | Local log-acceleration contrast (dex) |
| --- | ---: | ---: | ---: | ---: |
| SPARC photometry | 2.101 | 10.50 | 45.44 | +0.0389 |
| Zhang photometry | 1.390 | 10.98 | 41.46 | +0.0431 |

The observed speed at 5.92 kpc is 45.50 ± 1.30 km/s. With the same SPARC disc force, it requires 2.486 × 10⁹ solar masses of enclosed dark matter if the halo is spherical. The SPARC-anchored halo supplies 2.479 × 10⁹ solar masses. This agreement at the outer ring uses a fixed halo, before any velocity fit.

At the preselected radii 1.97, 3.95, and 5.92 kpc, the observed contrast is +0.1054 dex with a propagated diagonal error of 0.0168 dex. The tabulated Newtonian baryon term has contrast +0.1360 dex. Adding the smooth NFW force reduces the feature. Across both stellar anchors, forward stellar-mass offsets of ±0.15 dex, and concentration offsets of ±0.11 dex, the contrast is +0.0363 to +0.0468 dex. These offsets form a sensitivity grid for fixed spherical haloes. Radial covariance, halo response, gas reconstruction and the compiled force comparison remain open. [All scenarios](summary.json) · [Nominal predictions](nominal_rings.csv)

The radial velocity-error audit bounds the effect of unknown correlations and compares both velocity reductions at these radii. [Sensitivity results](../ddo154_feature_uncertainty_20261203/README.md)

## Reproduction

```sh
python provenance/tools/ddo154_photometric_halo.py SOURCE_CONTRACT NEW_OUTPUT \
    --sparc-archive /path/to/Rotmod_LTG_official.zip
```

`--force-run RUN` instead reads the checksum-verified force products. It adds the same photometric halo to the compiled Newtonian baryon force at each observation's native radii and reports the isolated QUMOND contrast alongside it. The compiled branch requires `SOURCE_CONTRACT` to match the run's contract. The screening results above use only the original SPARC radii so the tabulated baryon acceleration stays on the grid at which it was supplied.
