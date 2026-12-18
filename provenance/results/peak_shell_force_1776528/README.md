# Radial and transverse acceleration residuals at the parent epoch

Grammar 1776528 uses the LCDM parent gas in both field solves. The Newtonian calculation includes the LCDM particles. The QUMOND calculation uses the gas alone. The site l_PP and the other centres are the ones in [1776494](../peak_source_scatter_1776494/). All measurements use the periodic 256 cubed grid near z=49.

The aperture includes 257 cells within four grid spacings. Project each vector on the inward unit direction and average over each distinct nonzero lattice radius. The 14 shell means in profile.tsv are in m/s². Each mean has weight equal to the number of cells in its shell. This geometry cancels uniform acceleration. A synthetic test checks that cancellation with a linear inward field plus a constant vector.

At l_PP the full vector fit leaves 12.96% of the QUMOND norm. The squared residual splits into the shell means (12.36%), angular variations of the radial component (25.85%), transverse components (61.59%) and the central cell (0.19%). The script checks that these four terms reproduce the total at every centre.

A separate nonnegative fit to the shell means gives a multiplier of 0.7555 and a relative residual of 4.43%. Fitting only the inner 32 cells at radii up to two spacings gives 0.7108. Applying that multiplier to the 224 outer cells gives a residual of 7.84% of the outer QUMOND shell norm. These residuals have different denominators and fits.

Of 8,192 random centres, 2,692 have inward shell means at every radius in both models. For this subset the median shell residual is 3.78% and the median outer prediction residual is 8.71%. The subset uses signs from both models across all radii, so it is a descriptive selection. For the full random sample the corresponding medians are 6.03% and 15.02%. Arrays in shell.json give the 10th, 50th and 90th percentiles.

These are correlated early-time grid measurements. They neither establish circular motion nor provide a disc rotation curve or observational test of the RAR.
