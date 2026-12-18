# IC 1954 angular contrast fixed before the joint 768 cubed test

The earlier test in 1776712 transferred poorly. Job 1776722 uses the
same projections and normalization but fits each vector to both grids
together. The training set includes the four geometries at nominal CO
on the 256 grid and half, nominal and double CO on the 512 grid. The
zero-CO case remains a sensitivity calculation. Values labelled transfer
in this training archive are now in-sample scores for the 512 grid.

Use weights.json unchanged for 768 cells per side in two boxes of 64
and 96 kpc. Check all four geometries with molecular factors 0.5, 1, 2.
For each layout and for their union report the smallest QUMOND score
minus the largest Newtonian score in 1e-12 m/s². Positive values order
all sampled predictions. Report the nominal CO subset separately and
include the training cases in an additional union. Compare all four
vectors without selecting the best one. Test the three previously
sampled radii against the existing nominal CO spatial archive.

This is exploratory numerical transfer within one galaxy. Previous
spatial calculations exist for the original three radii at nominal CO.
No claim of independent galaxy validation or observational power follows.
Do not open observed velocities for this diagnostic.
