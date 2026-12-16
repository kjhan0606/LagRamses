# Bounded angular density perturbations in NGC 3351

Grammar 1764364 at 1b2bd5ce uses the same three disjoint spherical shells and sectoral harmonics as the [unconstrained test](../tshell3351_1764315/README.md). The [solver](../../tools/tcap3351.py) bounds the sum of harmonic amplitudes separately within each shell. This sufficient constraint guarantees positive densities with fractional perturbations at most the specified cap everywhere. The converse need not hold. These exploratory caps have no empirical frequency attached.

For each M/L, grid and CO mask we fit the QUMOND minus concentric NFW model odd radial acceleration pattern over 360 disc azimuths. The two contrasts are the bend and outer minus inner, each divided by its Euclidean weight norm. Together they project out the constant component across the three radii, including any constant frame acceleration. The mean radial force and even angular modes are outside this test. The Fourier fit includes odd orders 1 through 25. The [coefficients](coefficients.csv) minimize squared residual subject to the per-shell constraints by accelerated projected gradient. The linearized objective gap is below 1e-7 of the retained-mode zero-fit loss. Reported RMS includes all sampled modes.

[Residuals](fits.csv) are divided by the original RMS of the test target. Other-mask and fine columns apply the fitted density without refitting. The two masks and different grids share the same observations. These checks cannot establish independent predictive accuracy. The calculation uses no velocity data.

On the 640³ mesh the joint RMS remaining across both CO masks and both M/L endpoints is as follows.

| Fractional density cap | Remaining joint RMS |
|---|---|
| 0.05 | 76.6–78.9 percent |
| 0.10 | 65.2–68.5 percent |
| 0.20 | 52.1–57.3 percent |
| 0.40 | 38.2–43.4 percent |

At cap 0.20, transferring fits to the other CO mask leaves 52.9–58.4 percent. Transferring base-grid fits to the fine grid leaves 52.9–58.4 percent as well, to one decimal place. The original joint pattern changes by 20.1–22.4 percent of fine RMS between grids. No subtraction of this difference as independent noise is justified.

This is an inverse test with a prescribed radial basis. A density that reproduces a force component need not arise in an equilibrium galaxy or a cosmological hydrodynamic zoom. Calibrate the allowed density modes independently from resolved halo populations before making a model comparison. NGC 3351 remains a methods case.

Verify with `sha256sum -c artifacts.sha256`.
