# Local CDM volume in the Group 973 initial conditions

Grammar 1757244 used e9ece802 on the [z = 99 level 12 initial conditions](../g973_ic_1757119/README.md). The same [volume test as for Group 434](../zoom_ic_volume_1757224/README.md) found 3,917,190 cubes wholly inside the trace of 989 parent cells. The 94,012,560 tetrahedral volume ratios were all positive. Their minimum was 0.466336, and the minimum vertex Jacobian was 0.465352. The conservative trilinear Jacobian lower bound was positive for every cube. The minimum was 0.462546, the first percentile 0.664726 and the median 0.913517.

The [displaced mass assignment](../dwarf_ic_reach_1757160/README.md) retains complete stencils despite shifts of up to 7.88 fine cells per component. This volume check addresses the local deformation within the trace. Neither diagnostic tests global injectivity, the surviving mass at low redshift, or convergence of forces at the observed radii.

[Measurements](products/volume.csv) · [Regression tests](products/checks.txt) · [Inputs](parents.sha256)
