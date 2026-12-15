# Nested membership control for the 256³ and 512³ parent boxes

Grammar 1757016 used 2e7bd41e. The earlier test 1757003 failed because the synthetic fine reference counts omitted the factor of eight. The diagnostic caught the discrepancy for all 7501 groups. The corrected test preserved the membership algorithm and changed the replicated counts.

We assigned every child the old HOP label with reversed group numbering, reversed the order of the 134217728 rows and compared with the [old catalogue](../dwarf_catalog_1756883/README.md). Both the row and column totals, including unassigned cells, close. Every coarse cell has eight children. The [12 diagnostic pairs](products/synthetic_identity.csv) recovered all material. Split, merger, unassigned and tie cases are synthetic tests. There is no evolved 512³ membership here.

[Moving the old patches by one parent cell](products/registration.csv) leaves 67.0–84.8 percent of the original group membership in place across 12 groups and three axes. Median retained fractions are 78.0, 76.9 and 77.8 percent along x, y and z. A majority-overlap test alone is insensitive to a shift of this size. Validate lattice orientation, phase registration and initial ID transport separately.

[Checks](products/checks.txt) · [Selection and interpretation](../dwarf_selection_design/cross_resolution.md)
