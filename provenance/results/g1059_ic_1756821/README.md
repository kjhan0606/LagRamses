# Group 1059 at z = 99, L11 diagnostic

MUSIC 1756821 at 2dd2ba7d completed the lower-resolution version of the
[phase comparison](../g1059_phase_1756836/README.md). The full fields
remain under /gpfs/kjhan/RAR_QUMOND/initial_conditions/lcdm_g1059_l11_1756821.
The [initial geometry](ic/audit.json) covers 810 parent cells and 414,720
fine sites before displacement. The minimum L11 padding is four cells.
The full L8 noise array agrees exactly with the reference, and there are
no nonpositive traced gas densities. See the earlier L9 comparison for
the remaining phase differences.

Grammar 1757161 at 50b2465e checked the [displaced mass-assignment stencils](dwarf_ic_reach_1757161/products/groups.csv).
All eight CIC corners lie inside the marked domain at every traced site.
117 sites have fewer than four remaining layers, with a minimum of two.
Even the intersection of the five parent virial spheres contains 20 such
sites. Only 258,048 sites belong to that intersection and 264,704 to the
union. These are descendant sites of selected parent cells. Neither count
measures the final bound population.

Grammar 1757246 at e9ece802 found zero inversions in 9,327,528 simplexes
across 388,647 complete cubes in the [sampled displacement map](zoom_ic_volume_1757246/products/volume.csv).
The minimum lower bound is 0.52591. The result concerns the sampled domain
at initialization. Evolved contamination, gas survival, and convergence
of forces in the observed rings remain open. Keep this case as a geometry
control only. The L11 mass resolution falls short of the million-particle
target for Paper II.
