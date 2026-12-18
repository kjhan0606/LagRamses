# Paired force filters

Grammar 1778204 tested affine fields and checked the L14 LCDM snapshot
from 1776871. All fine cells in the central 192³ cube were tagged leaves.
Averaging each octet gives the common 96³ volume at L13 spacing.

Use the central 48³ cells for all filters. Use an unfiltered control
and normalized weights proportional to (1−r²/R²)³ out to radii 2, 4,
8 and 16 L13 cells. Compare vector differences at separations of
1, 2, 4 and 8 cells, both before and after removing the mean increment
along each axis. The affine tests require that all filters preserve
the linear field and recover an imposed 5% mismatch. This percentage
tests the estimator only. Report the relative L2 difference and
vector cosine separately at every separation. Report the fraction
of the original L14 amplitude remaining after smoothing to identify
cases in which filtering suppresses the signal itself.
