# Does the direction of the excess force constrain halo flattening?

[Grammar 1760515](direction/job.sbatch) reuses the [five NGC 2403 periodic field calculations](../ngc2403_vertical_grids_1751178/). Both force components are measured above the disc at the same cylindrical radius and height. The [earlier vertical test](../ngc2403_oblate_1751257/README.md) uses the midplane force at the same spherical radius and a finite grid of spheroid sizes. The present test allows every size. It is local and does not fit one halo across all positions. Neither calculation measures vertical forces in the real galaxy.

Let X be the inward radial excess over the Newtonian disc and Y the restoring excess at positive height z. For identical centres and aligned axes a spherical halo obeys RY = zX. A uniform oblate spheroid with ratio q has 1 ≤ RY/(zX) ≤ L(q). The ratio is a weighted mean of (1+u)/(q²+u), with positive weight 1/[(1+u)² sqrt(q²+u)]. An exterior point raises the lower integration limit above zero, removing the largest integrand ratios. The maximum occurs inside. Lower q increases the ratio at fixed u and shifts relative weight toward lower u. Every nonnegative mixture with q ≥ q0 must therefore satisfy zX ≤ RY ≤ L(q0) zX. These linear inequalities include zero force. They do not require a prior on scale radius or total mass.

[Local bounds](direction/bounds.csv) use the distance to the allowed directions in maximum component norm. We checked the force integrals by quadrature and the maximum violation against 120 linear programmes. We compared 64 spherical radii and two heights, five grids, two QUMOND and two Newtonian disc masses. The [medians](direction/directions.csv) sample the same locations in both force components. Independent choices of disc mass refer to the two tabulated values, 0.5 and 0.7. Interpolation of medians is not assumed. The [figure](figure/force_direction.pdf) from Grammar 1760534 takes the smallest bound over all 20 settings at each position.

| Minimum component axis ratio | Maximum of common lower bound at 0.5 kpc | At 1 kpc |
| --- | --- | --- |
| 1 | 1.8343 | 1.6102 |
| 0.6 | 1.3896 | 0.9566 |
| 0.4 | 0.9423 | 0.2124 |
| 0.2 | 0 | 0 |

Entries are in units of 10⁻¹¹ m/s². Zero means that the local direction alone gives no positive common bound. A particular global halo may fail even if every point passes separately. The limits do not apply to arbitrary tilted or triaxial haloes, a shift of the centre, or a freely chosen vertical stellar profile. The position was selected retrospectively. These are model differences, not measurement uncertainties or significance levels.

## Direct calculation from uniform lagRamses outputs

[Grammar 1760527](rays/job.sbatch) read the four existing [snapshots](rays/snapshots.json), verified hashes and matched the median force components of the 64 kpc, 125 pc calculation. We rechecked the signed inequality at two positions using all 64 azimuths at both signs of z and both stellar normalizations of each gravity calculation. For fixed QUMOND mass the signed combination RY − L z X is affine in the stellar normalization of the Newtonian disc for an individual ray. Its endpoint minimum therefore bounds all intermediate Newtonian normalizations, with the gas and geometry fixed. We make no interpolation claim for QUMOND.

The minimum RY/(zX) ratios were 4.66633 and 5.62349 at R = 3.454 and 8.435 kpc at |z| = 0.5 kpc. Exact matching in this model class requires at least one component as flat as about 0.25413 and 0.21318, respectively. The necessary axis ratio refers to a component, not to the whole mass distribution. The corresponding lower limits for q ≥ 0.6 were 1.3950 and 0.8541 in the table units. These are results for the archived grid, not limits on the observed galaxy. The two height signs and the 64 directions are numerical checks without independent measurement errors.

## Files

The [accounting](accounting.txt) records three successful one-CPU jobs. No new simulation output or backup was requested. Run sha256sum -c inputs.sha256 artifacts.sha256 inside direction/, figure/ and rays/. The first and second analyses include the fields or derived component tables needed for replay. The direct reader needs the four original 512³ force files in GPFS. The compact sampled.npz preserves the interpolated components in units of 10⁻¹¹ m/s² for the original four fields at both heights and signs. The columns in [rays.csv](rays/rays.csv) report signed gaps before clipping to zero. No adaptive-grid accuracy or continuum error estimate follows from these tests.
