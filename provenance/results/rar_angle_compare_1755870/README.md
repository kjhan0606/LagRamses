# A small orientation response at fixed ring-mean baryonic force

Grammar 1755870 at fe3325b matches the [125 pc quarter turn](../rar_relative_angle_1755807/README.md), [62.5 pc repeat](../rar_angle_fine_1755810/README.md) and [local vector control](../rar_angle_local_1755861/README.md). The quantity is log10 of the rotated divided by original ring-mean inward acceleration. Results refer to permutation of the gas relative to the stars on a periodic mesh. All reported Newtonian ring means agree to relative error below 7e-16. A fixed spherical halo preserves equality. Local vector fields change even when that mean stays fixed.

| Galaxy | Fine RMS (dex) | RMS mesh change (dex) | Fine RMS after fitting a constant and radial slope (dex) | Peak equivalent speed shift (km/s) |
|---|---:|---:|---:|---:|
| DDO 133 | 0.000742–0.000759 | 0.000082–0.000083 | 0.000282–0.000307 | 0.0472–0.0476 |
| DDO 168 | 0.003448 | 0.000065–0.000067 | 0.000104–0.000118 | 0.208–0.211 |

Ranges span two weightings of the same H I observations. DDO 168 has a nearly constant positive shift across three radii. Its middle-minus-interpolated log acceleration bend changes by +0.000221 to +0.000251 dex at 62.5 pc, and +0.000205 to +0.000229 dex at 125 pc. At 125 pc the pointwise simple-nu control instead gives −0.000578 to −0.000516 dex. That control applies the nonlinear factor to each midplane vector before averaging. The solved field includes the divergence and second Poisson solve. The sign reversal pertains to this synthetic change only.

The DDO 168 bend change is much smaller than the [0.037–0.039 dex propagated error](../ddo168_projection_1755770/README.md) for the baseline 46.5 degree scenario. DDO 133 uses ten different radii, so the RMS values serve as separate diagnostics. Two grids do not establish a continuum bound. Rotation moves substructure and may shift the baryonic centroid. This test neither predicts equilibrium streaming nor measures a real galaxy turning its gas relative to its stars. It supplies no independent detection or evidence against a responsive halo.

[Matched comparison](products/comparison.csv) · [Individual radii](products/ring_changes.csv)
