# Finite vertical layers in NGC 4414

Grammar 1762299 at 5f1b7ec7 uses the [stellar map and H I selection](../hgmatch_1762246/README.md) and retains [five frame prescriptions](../hgcore_1762281/README.md). This research made use of data from WSRT HALOGAS-DR1. No observed velocities enter.

The [solver](../../tools/hgz.py) places a normalized bilateral exponential above and below every deprojected mass element. Stellar and gas scale heights are (4,2) or (8,4) arcsec in equivalent linear units at the same distance. These are sensitivity choices. They are independent of the assumed intrinsic axis ratio in the photometric inclination estimate. The deprojection treats the projected flux as a planar map before assigning heights. A thick three-dimensional model has not been fitted to the images.

At nonzero planar separation R multiply the Newtonian point kernel by the expectation of [1+(Z/R)²]^(−3/2). Z is the absolute vertical separation. A midplane target uses exponential density exp(−Z/h)/h. For stars in an aperture average over the vertical tracer profile as well. For source height h and tracer height t the separation density is [h exp(−Z/h) − t exp(−Z/t)]/(h²−t²), with limit (1+Z/h) exp(−Z/h)/(2h) for equal heights. The calculation tests normalization, quadrature, interpolation, mass conservation, inversion symmetry and two direct force sums per convolution. The horizontal self term is zero by symmetry. The FFT padding covers all source to target displacements, giving an isolated field on the target square.

The [previous planar experiment](../hgfine_1762282/README.md) used softened nearest-site masses. Here cloud-in-cell deposition spreads linearized pixel footprints with 8×8 gas and 2×2 stellar subsamples. Bilinear interpolation evaluates midplane forces at exact target coordinates. Changes between experiments cannot be assigned solely to thickness. No deconvolution, dust correction or molecular gas model enters.

Each [case](cases.csv) requires 77 opposing pairs to satisfy the 0.05 dex limit at a single M/L between 0.5 and 0.7. The archive stores gas and unit M/L stellar fields in units of 10⁻¹⁰ m/s², indexed by spacing and case tag. Each [summary](summary.csv) row counts 16 correlated settings. Best and worst are extremes of maximum mismatch in dex at M/L 0.6 on the fine grid. Delta is its largest change under refinement.

No setting passes all seven rings for any common M/L in the tested interval. At M/L 0.6 the fine isolated cases range from 0.0792 to 0.0835 dex for stellar height 4 arcsec and from 0.0594 to 0.0655 dex for height 8 arcsec. Changes under refinement for the isolated and aperture references stay below 0.0037 dex at this M/L. The point reference shifts by up to 0.57 dex and remains numerically unresolved. Check the frozen triples separately before inferring that all candidate radii fail.

Verify with `sha256sum -c artifacts.sha256`.
