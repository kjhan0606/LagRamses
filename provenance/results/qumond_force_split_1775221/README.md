# Separating the force error of a uniform grid from the AMR difference

Grammar 1775221 linked the test at d65b3e1b to the verified objects from
[1775113](../peak_morton_build_1775113). Job 1775207 had stopped at mesh
construction. The native builder needs an empty level above the uniform
mesh. All cells in each control have the same width. The four archived
three-level summaries match byte for byte. The new diagnostic is off
unless RAR_TEST_FORCE_SPLIT=1. There is no change to the gravity solver.

The density in this test varies only along x. Its cell averages come
from the difference of the exact Newtonian forces on the faces. The
external field is transverse and has magnitude 0.5 a0. Planar symmetry
and the periodic zero mean fix the two face fluxes. A uniform central
gradient averages the two adjacent face forces. Independent compiled
uniform solves on 8³ through 64³ meshes reproduce these averages to
relative RMS below 1e-14. This simplification applies to the planar
test only. The adaptive solver computes both Poisson solutions.

For every leaf, C is the analytic force at its centre, U the uniform
discrete force for that leaf width and position, and A the published
adaptive force. We compare A−C, U−C and A−U. The last includes nonlocal
effects of the other levels. Each norm uses leaf volumes and the same
RMS of C in its region. The squared norms add with the signed cross term
2〈U−C,A−U〉/〈C,C〉. The job checks that identity for every row.

| Base 16³, a = 0.02 | Total | Uniform | Adaptive minus uniform |
|---|---:|---:|---:|
| First interface | 11.20% | 10.20% | 4.68% |
| Second interface | 5.14% | 3.34% | 5.25% |
| Either interface | 10.47% | 9.45% | 4.78% |
| One face crossing away | 10.72% | 10.46% | 1.11% |
| Two crossings away | 13.34% | 13.12% | 0.62% |
| At least three crossings away | 12.34% | 12.26% | 0.47% |

The additional error falls away from an interface. A buffer alone
does not ensure accurate forces. The last row combines several leaf
widths. The regional denominator and sampled volume change across rows.
These percentages cannot set physical error bars on a galaxy.

In measures.txt the columns are tag, base level, expansion factor,
region (1 through 6 in the table order), leaf count, total, uniform,
adaptive minus uniform, transverse and signed cross term. The last
five columns are dimensionless. The first four are fractional RMS.
