# Fixed-separation comparison test

Grammar 1778162 checked that averaging eight child accelerations
recovers an affine field at the parent centre. Differences at one,
two and eight coarse cells remove a uniform acceleration, and
subtracting the mean difference in each direction removes an affine
gradient. Scaling the vectors by 1.1 gives a relative L2 error of 0.1.

Job 1778168 requires both L13 series. We compare the same positions at
the eighth step in the two gas-only runs. Both central cubes, 48 and
96 L13 cells across, must be fully covered and marked. Separations of
1, 2, 4 and 8 coarse cells correspond to about 182, 365, 729 and
1458 proper pc. Each model must be compared separately because
similar fractional errors can cancel in their ratio. Two resolutions
give a sensitivity measurement, not an asymptotic convergence order.
