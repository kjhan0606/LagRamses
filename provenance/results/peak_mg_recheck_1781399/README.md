# L14 acceleration sensitivity to extra multigrid cycles

Grammar 1781318 used the calibrated LCDM inputs of 1781289. Build 1781313
sampled the native force gradient at the original stopping criterion and
after two and four extra cycles. The diagnostic continued with the last
potential. The second solve therefore tests its own updated state.
Both runs reported the same numbers of L14 grids at each epoch.

| Quantity | First solve | Second solve |
|---|---:|---:|
| L14 cells | 31772728 | 32558728 |
| Accepted cycle | 4 | 6 |
| Relative residual at acceptance | 5.693e-5 | 1.133e-4 |
| Squared residual at acceptance | 4.175e-22 | 1.750e-21 |
| Relative L2 difference from four extra cycles | 2.131e-7 | 6.513e-7 |
| Relative L2 difference between two and four extra cycles | 2.031e-9 | 7.803e-8 |
| Peak change divided by peak acceleration | 1.356e-6 | 4.773e-5 |

The second solve satisfied the squared residual floor near 1e-20.
The L2 denominator uses the force after four additional cycles. These
differences test sensitivity to iteration count at fixed spatial resolution
within each solve. They provide no upper bound on local force errors.

A shell variable collision in 1781318 skipped the force summary after the
transport checks. The first recheck (1781393) compared the new audit script
and revision to the original job. Job 1781399 verified the original manifests,
then checked the six copied records separately. It used the archived raw
measurements without rerunning the hydro step. The checker now uses each
epoch's grid count because refinement changes the mesh.
