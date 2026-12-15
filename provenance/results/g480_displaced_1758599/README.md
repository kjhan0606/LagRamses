# Initial displacement and CIC coverage of Group 480

Grammar 1758599 ran [the displacement test](../../tools/g480_displaced.py) at 4026e5f2 on the [L11 ICs](../g480_ic_1758457/README.md). It reproduces the single-precision rounding of normalized particle displacements and tests all eight cell centres of each cloud-in-cell stencil against the raw MUSIC mask. A zero-weight corner also has to fit. The three sets use nested subsets of the same five-radius realization.

| Radius multiple | Sites | Incomplete stencils | Minimum additional layers | Fewer than four layers |
|---|---:|---:|---:|---:|
| 3 | 1,182,208 | 0 | 3 | 14 |
| 4 | 1,334,272 | 0 | 2 | 42 |
| 5 | 1,500,160 | 0 | 2 | 44 |

All displaced centres remain in the rectangle and mask despite a maximum one-axis shift of 13.997 fine cells. The [44 sites](by_parent.csv) with reduced clearance motivate checking the realized AMR map and later contamination. The mask alone cannot certify the force or the evolved halo membership.

[Results](displaced.json) · [Input hashes](parents.sha256)
