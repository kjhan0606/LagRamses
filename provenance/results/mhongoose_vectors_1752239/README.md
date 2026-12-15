# Matching in an arbitrarily accelerating frame

The [Astra 6.3 recommendation and prior rules](../mhongoose_centres/README.md)
fix the spatial origin at the S4G centre. The [original run](../mhongoose_frames_1752160/README.md)
identified an endpoint degeneracy. The present calculation replaces
the Cartesian feasibility labels. The same gas and stellar fields
enter both runs. The force grids have 250 and 125 pc cells.

For inward accelerations P and M at opposite positions, define
H = (P+M)/2 and C = (M−P)/2. A translation in acceleration adds a
scalar to P and subtracts the same scalar from M. For a finite
log tolerance d, positive inward accelerations require H > 0 and
the scalar must lie in [C−kH,C+kH] with k = tanh(d ln(10)/2).
All three intervals for a given angle and radio map must intersect.
Pairwise lower versus upper endpoint comparisons are sufficient for
intervals on a line. Use a common stellar normalization t as in the
[stellar analysis](../eso_pair_ml_1751907/README.md). Include both
pure endpoints and permit H = 0 in the relaxation. The numerical slack
is 1e-11 of the largest absolute component. Bisection in k gives a
conservative lower bound on the tolerance in dex.

A surviving angular relaxation triggers a linear program for a vector
per radio map and a single vector for both maps. Require positive H and
an interior t. For a common solution the program reconstructs the
unscaled accelerations in SI units and recomputes the maximum log ratio
directly. A feasible solution gives an example, not an inferred motion.

Grammar 1752204 failed while assembling a summary after the first
Cartesian change. A variable assigned in the nesting check had
overwritten the dictionary of grouping keys. The correction added
a complete mock summary test. Job 1752239 ran on grammar037 for
6 s with 118276 KiB peak step RSS and passed five synthetic tests.

The [joint summary](products/summary.csv) gives no angular match at
0.03 dex at either spacing. At 0.05 dex one triplet in NGC 7424
admits a common vector on the 250 pc mesh. The numerical witnesses
reach the threshold within floating point precision. The 125 pc
relaxation excludes every joint triplet. For the same case the
[triplet table](products/triplets.csv) permits a comparison of the
two maps separately. The lower bounds are for independent angular
shifts. A uniform Cartesian shift can require a larger tolerance.
