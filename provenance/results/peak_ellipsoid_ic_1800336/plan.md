# An L14 region for the traced dark matter

The [parent histories](peak_z9_parent_pair_2026-12-21.md) give 41
source cells for the particles within two parent intervals of
(15, 226, 88) near z = 9. The existing L14 mask covers seven of
these cells completely. The original aperture at z = 99 contains
33 cells, of which 24 occur among the 41. The
[union](results/peak_tier_source_1800306/source.csv) therefore has
50 cells. These are zero-based coordinates before the MUSIC shift.

[Grammar 1800306](results/peak_tier_source_1800306/summary.json)
used revision 9c5d734f and the [archived particle origins](results/peak_idtrace_1799921/origins.csv).
We measured displacements from the centre of the selected parent
cell with periodic wrapping. Each source cell is a cube with 64
L14 intervals on each side. We expanded each cube along every
axis by the same margin on both sides. The smallest centred sphere
has the radius of the most distant corner.

We also [fit a centred ellipsoid](tools/peak_tier_source.py).
For corner positions x in parent intervals, we impose |T x| ≤ 1
and minimize −log det T over upper triangular matrices with positive
diagonals. We increased the fitted semiaxes by one part per million
and verified every corner. Convexity then guarantees containment of
each full cube. The reported matrix is 256² TᵀT in box coordinates.

| Extra L14 layers per side | Sphere radius in parent cells | Sphere volume in millions of L14 cells | Ellipsoid volume in millions | Fully enclosed sources at radius four out of 252 |
|---:|---:|---:|---:|---:|
| 0 | 3.571 | 49.99 | 36.85 | 66 |
| 12 | 3.814 | 60.90 | 48.64 | 90 |
| 24 | 4.068 | 73.91 | 63.06 | 118 |

The last column uses the ellipsoid and tests the original cubes
without an extra margin. The 50 unexpanded cubes alone would
contain 13,107,200 fine cells. The enclosing volumes include space
between them. The [previous test](results/peak_tier_check_1800032/summary.json)
found a largest initial displacement of 9.79 fine intervals along
one axis inside the seven central parents. The two nonzero margins
probe sensitivity to a larger displacement. Neither guarantees
adequate clearance in the expanded region.

Use the 12-layer case as a candidate for a mask test. Regenerate the
actual discrete masks with identical phases for both models and
verify absolute registration, displaced particle positions, the
cloud-in-cell stencil, incoming coarse particles and memory after
buffering. Preserve the existing L11 coverage. The volumes above
exclude MUSIC padding and mesh buffers. They cannot predict the
number of particles bound to a galaxy. The dark matter paths
constrain one component of the source region. The gas trajectories
and the final contamination still need separate checks. The two
models do not identify a matched galaxy here.
