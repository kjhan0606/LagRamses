# Early effect of changing the adaptive refinement threshold at fixed L11 mass

This interim check uses the first three closed force records from runs 1759522 and 1759618. The [runner](job.sbatch) checked the binary, initial sites, configuration and file hashes and confirmed each force record covered 1,500,160 tagged sites. Both runs use the same GRAFIC realization. The namelists differ only in the refinement threshold, eight versus four counts from the eligible particles. The [initial sample](../g480_force_1759063/README.md) precedes adaptive changes. The control uses the same time integration parameters. Any subsequent differences can include changes to particle trajectories and the effects of the gravity solver on the altered mesh.

For each region, subtract its mean acceleration separately from each field before differencing. Divide the RMS vector difference by the reference RMS after centring. Each of the 2,930 original L8 mass elements contains 64 equal L10 blocks with eight L11 particles each. The [analysis](../../tools/g480_impact.py) decomposes the squared difference into the contribution from the mean difference of each L8 parent and the residual within each parent. It verifies the sum and checks both terms on synthetic fields. The shear comparison uses the symmetric trace-free part of the acceleration gradient estimated on the original lattice within each parent.

A flagged L10 block contains at least one particle recorded on a coarser level or using the coarser force stencil in either calculation. If a control epoch requires interpolation, both bracket endpoints enter this flag. A force difference at a fully refined block can arise through the surrounding gravitational field. The [table](impact.csv) gives a descriptive association with local resolution. It cannot identify the physical origin of a discrepancy by itself.

## First two evolved samples

Grammar 1759796 ran revision c0a47b0d. The previous analysis 1759749 stopped in a zero-shear synthetic check before reading the fields. A residual of 1.8e−17 from subtracting nearly equal gradients exceeded a fixed absolute tolerance of 1e−18. The revised check scales absolute tolerance by 128 times machine epsilon times the maximum component amplitude. This change affects the consistency assertion only. The full analysis 1759801 replaces the pending 1759648.

The clocks agree exactly at all three epochs. All initial differences vanish. The table reports relative RMS differences after removal of the regional mean, and the share of the squared difference on flagged blocks.

| Selection | Step | Flagged blocks / total | Acceleration (%) | Shear (%) | Flagged share (%) |
|---|---:|---:|---:|---:|---:|
| Five-centre virial intersection | 1 | 2325 / 74880 | 0.2225 | 1.0131 | 77.71 |
| Five-centre virial intersection | 2 | 2245 / 74880 | 0.2189 | 0.9537 | 76.25 |
| Inner union | 1 | 0 / 3072 | 0.0519 | 0.1200 | 0 |
| Inner union | 2 | 0 / 3072 | 0.0488 | 0.0932 | 0 |

For the virial intersection at step two, the between-parent and within-parent terms are 0.0921% and 0.1985% in quadrature. The stricter refinement choice of four retains all traced sites on the finest grid with no fallback here. Even in the inner subset where both runs retain the finest sampling, there is a measurable difference. Selection uses [initial labels from the z = 0 parent](../g480_members_1758840/README.md). These values describe a short dark matter calculation before collapse. They provide no direct uncertainty estimate for galaxy rotation curves.
