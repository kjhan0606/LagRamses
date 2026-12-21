# Where the same initially tagged gas ends up at redshift nine

We tagged all gas inside the same sphere of radius 12 base-grid intervals at redshift 99 in the ΛCDM and QUMOND parents. The runs share primordial phases. The transfer functions, matter contents, expansion histories and force laws differ. The original centre (15, 226, 88) was chosen using the QUMOND field. At the endpoint, one L8 cell spans 0.390625 comoving Mpc/h or 57.9 proper kpc. These runs resolve the redistribution of a large initial patch. They do not resolve galactic rotation curves. [Parent and tracer details](peak_origin9_2026-12-21.md)

## Location and concentration

In each branch we normalized the final tracer field to its total tagged mass. The overlap is the sum of the smaller normalized mass in each corresponding cell. Its initial value was 98.34%. Grammar 1801338 reproduced the endpoint overlap of 5.24% at the same coordinates. Translating the ΛCDM field by (−4,+5,+3) cells raises the overlap to **6.72%**, the largest value over all periodic integer translations. Even an arbitrary permutation of individual cells can raise the overlap only to **11.46%**. These results quantify the difference in the concentrations of the normalized tracers. They measure neither the positional offset of a galaxy nor the fraction of identical fluid elements.

We included a cube 49 cells across and bounded missing normalized mass by 10⁻¹² including a numerical allowance. The overlap integral of paired superlevel masks equals the sum of cellwise minima. Geometrically spaced mass thresholds give bounds on this sum at every relative shift. We compared the 23 remaining candidate shifts directly. No shift can recover overlap beyond the reported maximum plus the tail allowance. Sorting both mass vectors in descending order maximizes the sum of minima over arbitrary permutations. This follows because at each mass threshold the common count cannot exceed the smaller of the two counts, and sorting achieves that count at all thresholds. [Input checks, scores and shifts](results/tag_align_1801338/summary.json)

| Tagged mass enclosed | Minimum QUMOND cells | Minimum ΛCDM cells | Minimum common cells |
|---|---:|---:|---:|
| 50% | 8 | 2,158 | 2,158 |
| 90% | 64 | 5,389 | 5,389 |
| 99% | 392 | 6,973 | 6,973 |

The last column concerns a freely shaped set of endpoint cells enclosing the specified fraction in each branch. Ranking cells by a weighted mixture provided feasible sets. An upper bound on the mass that any given number of cells can hold in the mixture gave a matching lower bound on the required number. These counts are not an initial refinement mask and cannot be converted into a particle count for a galaxy.

## Shared regions and local gas origin

Grammar 1801344 used a separate grid index reconstruction and verified the original HDF5 snapshot checksums. At 90% the most concentrated 64 QUMOND cells contain **0.973%** of the ΛCDM tracer at the same positions. The 5,389 most concentrated ΛCDM cells contain **92.28%** of the QUMOND tracer, so the ΛCDM selection itself realizes the common minimum. Of the 64 QUMOND cells, 63 share a face-connected component. All 64 connect when diagonal contacts count. The 5,389 ΛCDM cells form one face-connected component. At 50% the eight QUMOND cells instead split into seven face-connected groups. Connectivity at a selected mass threshold cannot establish whether the gas forms a bound object.

The 64 cells contain 90.07% of the QUMOND tracer, but only 67.33% of their total gas carries the initial tag. The other 32.67% entered from outside the initial radius-12 sphere in this parent calculation, subject to numerical mixing of the advected label. In the 5,389 ΛCDM cells the tagged gas makes up 90.39% of the total. These fractions use gas within the indicated cell sets as the denominator. They differ from both the fraction of the entire patch captured there and the earlier measurements in fixed spheres. [Connected components and mass fractions](results/tag_regions_1801344/regions.csv)

Use the common initial coordinates to compare the two environments. Allow each model to develop its own final mass distribution. Even the best rigid shift leaves little overlap. At the original coordinates the 64-cell QUMOND selection misses nearly all the ΛCDM tracer. The directional and radius-24 parent tracers address a separate question about the size of the initial volume needed to supply QUMOND. The present calculation cannot select that volume or separate a change in gravity from the other differences between these parents.

![Mass of initially tagged gas projected along the simulation z axis](results/tag_map_1801363/tagged_gas.png)

The colour scale measures the fraction of each branch's tagged mass in a projected cell. Both panels use the same positions and colour scale. The contours enclose at least 90% of the projected tracer mass. They differ from the three-dimensional minimum-volume cell sets in the table. The map is a comoving projection of large-scale gas at redshift nine. [PDF figure](results/tag_map_1801363/tagged_gas.pdf) · [Projected mass checks](results/tag_map_1801363/projection.json)
