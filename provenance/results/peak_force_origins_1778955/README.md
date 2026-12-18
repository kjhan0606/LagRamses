# Dependence of the local CDM acceleration on the grid origin

Grammar 1778955 used the two early LCDM particle catalogues and the [reference force table](../peak_cut13_localforce_1778547/) at a = 0.01007596192292711. The catalogues stay fixed. For each catalogue we assigned CDM mass by cloud in cell (CIC) at its own native spacing with every combination of zero and half-cell offsets along the three axes. We evaluated the same spherical shell kernel for every offset. The outer radius is 16 L14 cells and the inner radii are 4 and 8 L14 cells. The grid with half-cell offsets in all directions reproduces the reference CIC vectors. The code checks total deposited mass and cancellation for a uniform density.

The NPZ archive gives offsets in units of the corresponding grid spacing and 343 centres in L14 cells relative to the common origin. The acceleration arrays in m/s² have axes for offset, centre and Cartesian component. Each resolution difference below is the norm of the L13 minus L14 vectors divided by the L14 norm for that estimator. For the eight origins we first average the vectors at each site.

| Inner radius (pc) | Native CIC | Eight origins | Direct CDM | Recorded total AMR |
|---:|---:|---:|---:|---:|
| 365 | 14.72% | 10.49% | 3.10% | 13.67% |
| 729 | 12.19% | 6.91% | 1.44% | 11.43% |

At 729 pc the discrepancy between the L14 CIC vectors and the direct particle sum falls from 5.54% to 1.38% after averaging. The L13 discrepancy falls from 13.50% to 6.69%.

Let T be the recorded AMR resolution difference and C, M and P the corresponding differences for native CIC, averaged CIC and direct particles. Projecting C−M, M−P, P and T−C on T and dividing by its squared norm gives 0.927, 0.057, 0.014 and 0.003 at 729 pc. Their sum before rounding is unity. Individual terms partially cancel in directions perpendicular to T. These projections cannot be interpreted as variance fractions.

Grid alignment matters for this local estimate. Averaging changes the sampling and the effective smoothing. The residual after averaging still exceeds the direct difference. The recorded AMR field includes gas and comes from the actual evolution. The eight offsets change only the subsequent estimate from CDM particles. They do not improve the force used during evolution or demonstrate convergence at disc radii. Repeat the comparison at the later common epoch before inferring a physical difference between gravity models.
