# Inclination interpolation on both DDO 133 meshes

Grammar job 1753909 used the [same minimization](../ddo133_segments_1753905/README.md)
as the preliminary three-angle diagnostic. We recovered the full
[discrete grid](../ddo133_tiltgrid_1753775/README.md) before minimizing
along the piecewise linear projected velocity curves.

With five nodes and independent errors on the fine grid, interpolation
reduces the independent-angle NFW distance by at most 0.0511 whitened
units. The counts remain 21 for NFW and 350 for DC14. The
[summary](products/summary.csv) and [angles](products/pairs.csv)
refer to interpolation between predictions. We have no guarantee
of linear variation of the gravity solutions between nodes.
