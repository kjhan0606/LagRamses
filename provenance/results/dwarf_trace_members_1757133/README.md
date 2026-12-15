# Actual coarse membership and projected fine counts

Grammar 1757133 used revision 78250bfb. It queried all particles of the 256³ parent at z = 0 using each of the [five measured centres](../dwarf_trace_all_1756982/products/centers.json) and the corresponding spherical radius. Each integer count agrees to within one particle with its interpolated spherical mass. Both two- and three-radius HOP traces matched their stored particle IDs. Each four-radius union plus HOP matched the original trace exactly, including the stored initial cell coordinates.

| Group | Inside all five R200c spheres | Inside any | Membership varies | L11 children of common cells | L12 children of common cells |
| --- | ---: | ---: | ---: | ---: | ---: |
| 973 | 492 | 504 | 12 | 251,904 | 2,015,232 |
| 1059 | 504 | 517 | 13 | 258,048 | 2,064,384 |

The [counts](products/counts.csv) use 512 or 4096 potential children for each L8 cell. The [earlier projection](../dwarf_zoom_regions_1757092/README.md) uses interpolated masses. The two estimates answer different questions. For example, 504 of Group 1059's parent particles lie inside every sphere even though the smallest individual sphere contains 509. One of the common particles lacks this HOP label.

Group 1059's initial z width increases from 12 to 68 coarse cells between the one- and two-radius unions. It reaches 69 at three and four radii. Both groups have zero HOP members beyond the four-radius union. Reducing the four-radius cut to three would retain this wide span. No outer material was removed in this check.

[Membership masks](products/blocks.npz) are indexed by the saved parent IDs. The coarse mapping was inferred at early time. The forecast assumes one fine CDM particle per refined child. A mass split, baryonic motion and new small-scale modes can change the final membership. Neither table demonstrates a million high-resolution particles in a recovered halo. Verify the displaced initial mask, then the fine particle masses, contamination and forces in the evolved object.
