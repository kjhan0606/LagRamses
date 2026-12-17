# Independent native AMR inventory diagnosis

Grammar job 1769117 completed the requested diagnostic. The native evolution
still aborted at the original mass-conservation check (native exit 137).
The cached composite reduction reported masses 1.0000000242510074 before
and 1.0000000242542844 after remapping, a relative difference of 3.27693e-12.
The independent traversal of native owned leaves, with extended precision
local accumulation, measured a total difference of 6.00078e-17 between the
printed per-level sums. The original rejection therefore reflects numerical
summation error in this measured gas-mass inventory. The other conserved
variables were not independently summed in this diagnostic.

The first remap grew the leaf count from 47,600,715 to 111,414,780. At level 8
alone, about half the background cells were marked. The old `m_refine`
values translate to a one-mean-density threshold because `mass_sph` is
the L13 initial gas mass. The independent zoom follow-up uses an explicit
eight-mean-density criterion for the background, together with the advected
resolution tag. It uses the same registered ICs. The changed criterion is a
choice of numerical resolution policy, not evidence of force convergence.

The source correction accumulates 256-cell block sums in extended precision
for all gas inventory components and their absolute scales. It leaves both
the mass and component-wise rejection thresholds at their original values.
The subsequent native verification must still pass the remap and field solves.
No new snapshot was written by this diagnostic.
