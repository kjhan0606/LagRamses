# Readiness of the cross-resolution material comparison

Grammar 1757027 at 22d400a6 reran the [synthetic control](../dwarf_overlap_1757016/README.md) after introducing the [resolution and ambiguity rules](../dwarf_selection_design/cross_resolution.md). The 12 constructed identities all reached check_both_centers. The manufactured split, merge and unassigned checks passed and an artificial mass limit above all test masses marked the cases below the limit. The shifted-cell table matches the previous version byte for byte. These labels come from replicated coarse groups, not from a second evolved parent.

Production chain on Grammar, pinned at submission

| Job | Required success | Product |
| --- | --- | --- |
| 1756863 | Completed MPI gate 1756340 | 512³ z=0 one-fluid parent |
| 1756897 | 1756863 | HOP catalogue, spherical masses and photometric ranks |
| 1756990 | 1756897 | Per-group initial cell assignments and centring diagnostics |
| 1757032 | 1756897 | Bidirectional coarse and fine membership tables |

An overlap and a centre check answer separate questions. Group numbers are local to a parent. Use the overlap tables to look up partners. A partner outside its parent's ranked set requires a separate centre and neighbour check. Hold any claim of cross-resolution stability pending those checks.

[Checks](products/checks.txt) · [Synthetic identities](products/synthetic_identity.csv) · [Coordinate displacement](products/registration.csv)
