# Three-way comparison on the intersection of L14 leaves

Grammar 1777759 used three offset synthetic meshes with separate holes
and known linear acceleration fields. The estimator recovered the
expected amplitude ratios and negative cross term at all three lengths
and boundary exclusions. Job 1777761 requests the same analysis on
three evolved snapshots once 1776871 and 1777551 pass.

Each vector below collects acceleration increments across exactly the
same cell pairs. Q is QUMOND, N is Newtonian gravity for baryons alone
and L is ΛCDM. The code normalizes the following identity by ||L||².

    ||Q − L||² = ||Q − N||² + ||N − L||² + 2 (Q − N) · (N − L)

Q and N share the initial conditions, background and integration settings.
Their difference includes the gas response to the gravity law. The term
N − L also contains differences in the initial transfer functions, mass
content and background. A negative cross term indicates cancellation.
No single term measures the effect of adding CDM at fixed gas density.

The analysis uses tagged L14 leaves only, so finer ΛCDM cells are
excluded. Samples at each separation share cells. They are not independent
galaxies. The test concerns the initial growth of structure before a
rotation curve can be defined.
