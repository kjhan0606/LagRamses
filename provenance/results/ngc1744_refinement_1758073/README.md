# Gas resolution in undamped NGC 1744 tracer discs

Grammar 1758073 at 18020e19 evolves 96 gas discs on the same 512³ gravity mesh with 64 kpc period. This [test](../../tools/ngc1744_refinement.py) keeps all four stellar reconstructions, three pattern speeds, both gravity laws, closed annular walls and a common 8 km/s dispersion. Explicit drag vanishes. The gas tracer feels the imposed monopole and rotating m=2,4 components. The source field remains fixed. Numerical dissipation, the H I projection and the observational beam can all affect the result. No measured velocity field entered.

| Gas grid | Radial step (arcsec) | Azimuths | Minimum RK steps per 10 Myr |
|---|---:|---:|---:|
| Coarse | 4 | 64 | 24 |
| Medium | 2 | 128 | 48 |
| Halfdt | 2 | 128 | 96 |
| Fine | 1 | 256 | 96 |

The medium configuration must reproduce the [previous zero-drag runs](../ngc1744_damping_1757954/README.md) including the individual ring measurements, conservation diagnostics, and morphology selections with and without an omitted ring. The synthetic beam projection integrates over each gas mesh. Spatial refinement changes both the flow discretization and this quadrature. The nominal temporal step also changes on the coarse to medium to fine sequence. Halfdt isolates the time adjustment on the medium mesh.

## Two comparisons

* For each mesh and stellar case, independently select the pattern speed and elapsed time in each law by fitting the complex H I quadrupole over six radii. Refit the smooth C1 ratio and apply it to all NFW velocity coefficients. Repeat after omitting each ring from both fits. The resulting third-harmonic gaps are projected RMS over six rings and azimuth, weighted in each beam by the evolved gas.
* For the numerical comparison freeze the histories at the two choices made on the medium mesh. Refit only the C1 trend. Measure changes of the full signed difference vector (C3,S3) across radii and the unscaled third harmonics of each law. A small change of the norm alone could miss a phase shift. Density changes use the complex m=2 mass moments and are dimensionless.

## Results

All 96 histories reached 180 Myr without step subdivision. The four configurations used 432, 864, 1728 and 1728 steps respectively in the order stated above. The unscaled coefficient and conservation checks passed. The medium and fine meshes selected the same histories in all four cases. Both laws selected pattern speed 10 km/s/kpc. QUMOND selected 60 Myr in A, C and D and 50 Myr in B. NFW selected 100 Myr in all four.

| Stellar case | Coarse reselected | Medium | Fine | Fine omitted | Coarse to medium vector shift | Medium to fine vector shift |
|---|---:|---:|---:|---:|---:|---:|
| A | 1.1984 | 1.1931 | 1.2022 | 1.0751 | 0.0258 | 0.0139 |
| B | 1.5823 | 1.3571 | 1.3709 | 1.3836 | 0.0374 | 0.0202 |
| C | 1.2309 | 1.2259 | 1.2354 | 1.2468 | 0.0263 | 0.0142 |
| D | 1.2308 | 1.2259 | 1.2354 | 1.2466 | 0.0263 | 0.0142 |

All entries in km/s. The last two columns use fixed histories. In B the coarse solution at the medium choices gives 1.3313 km/s. Reselecting the QUMOND epoch from 50 to 60 Myr brings it to 1.5823. For A, C and D the coarse NFW epoch switches from 100 to 110 Myr. Discrete changes in the selected histories can amplify a smaller numerical shift.

Halving the time step at fixed medium spacing shifts the difference vector by less than 0.00002 km/s. The shift from halfdt to fine is 0.0139 to 0.0202 km/s. At fixed histories the medium to fine changes in the individual unscaled harmonics reach 0.0267 for QUMOND and 0.0292 km/s for NFW. The finer gas solutions support the persistence of the conditional gap. These changes do not bound the continuum error or validate a physical model for gas dissipation. The omitted density error at fine resolution favors QUMOND in A and B and NFW in C and D. Neither a preferred law nor observational detectability follows.

[Selections](products/selected.csv) · [Fixed histories](products/changes.csv) · [Omissions](products/folds.csv) · [Rings](products/rings.csv) · [Integration](products/checks.csv)
