# First reference-frame calculation, superseded for Cartesian feasibility

Grammar 1752160 completed in 6 s on grammar037. The independent
angular intervals exclude all covered triplets at 0.03 dex and leave
one joint triplet for NGC 7424 at 0.05 dex on the 250 pc grid.
The original Cartesian solver maximized the smallest pair sum.
The maximum landed at a pure stellar endpoint for NGC 7424, although
a finite stellar normalization was feasible in the restricted range.
A boundary label does not exclude an interior solution. Do not use
the uniform counts from the original run for inference.

The new solver maximizes a positive margin on the scaled pair
half-sums, t, and 1−t together. The program compares independent
uniform vectors with a single vector across both radio maps,
replays common-vector solutions in physical units, and checks
containment of the restricted M/L result in the larger interval.
The original inputs, outputs, and revision remain available for audit.
