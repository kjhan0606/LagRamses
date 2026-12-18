# Gas criteria for black hole seeds in the early pilot

Grammar 1782447 repeated the deterministic stellar checks from 1782445
and compared two necessary gas criteria from kjhan_make_sink. That
subroutine is identical at the two pinned source revisions. With star
formation enabled it uses n_star = 1 hydrogen atom per cubic centimetre
for the gas threshold. It also compares the density to the Jeans
threshold based on four cell widths and the local specific internal
energy. This is a replay of the implemented prescription, including
its cosmological gravity factor in each branch.

Of the tagged L14 cells, 30114000 of 30114000 pass the Jeans criterion
in QUMOND and 21323185 of 30109000 in LCDM. Zero cells in either model
reach the gas density threshold. Thus no cell could meet both gas
requirements in these snapshot states. The gas thresholds alone cannot
establish black hole production. This replay does not reconstruct the
stellar density and dispersion checks, the timing of the seed window
or distances to existing black holes.

The pilot has no finer cells. A synthetic octet tests the factor of four
in Jeans density under one additional refinement at fixed physical state.
Job 1782450 repeats these cuts once the calibrated pair is available.
