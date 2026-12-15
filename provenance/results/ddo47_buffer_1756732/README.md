# Group 1059 initial region sensitivity

Grammar 1756732 at e1c5f429 recovered the [original 770 cells](../ddo47_trace_1756700/README.md) and their particle IDs exactly. Cases 3, 4 and 5 add all particles inside the corresponding multiple of R200c around any of the five centres using each centre's own radius. Case 0 retains the original HOP trace. All include HOP members.

The [table](products/summary.csv) counts target blocks with at least one corner outside each candidate ellipsoid. The fit uses the convex hull of parent-cell corners expanded along each axis by the specified number of L12 cells. An iterative ellipsoid fit is rescaled to cover every expanded corner. Volumes estimate the continuous ellipsoid and its bounding box before MUSIC padding, alignment and discretization.

| Trace | Parent cells | Approximate L12 cells with 4 layers | Incomplete blocks from five-radius sample |
| --- | ---: | ---: | ---: |
| Original | 770 | 58,184,853 | 31 |
| Three radii | 771 | 58,184,853 | 31 |
| Four radii | 810 | 63,655,042 | 7 |
| Five radii | 868 | 148,465,919 | 0 |

Use [four radii with four layers](products/region_4_4.ini) for the first GRAFIC geometry check against [810 cells](products/points_4.txt). Even eight layers on the three-radius trace miss four blocks from the four-radius set. The four-radius choice still excludes parts of seven blocks from the five-radius set. This is a cost compromise for technical testing. A clean evolved inner halo requires a particle contamination test.
