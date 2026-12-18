# Sensitivity of the calibrated QUMOND zoom at z = 99

Grammar 1782073 froze the first complete force publication from the
ongoing runs 1781290 and 1781331. The two published records agree.
The accuracy build also repeats the two linear solves on private arrays
starting from the original solutions. Tightening the tolerance from
1e-9 to 1e-10 took 109 and 97 extra iterations. This comparison does
not propagate the tighter solution through time.

| Region | Cells | Centred RMS / total RMS | Relative change in centred acceleration |
|---|---:|---:|---:|
| All L14 leaves | 30,114,000 | 0.031244 | 1.45e-7 |
| L14 within 1458 proper pc | 17,592 | 0.002614 | 9.20e-7 |

Each measurement subtracts the mean acceleration vector of its own
equal-volume cells. The centre is (0.501953125, 0.501953125, 0.501953125)
in fractional box coordinates. The local field has a large common
acceleration. Comparing the full vectors alone gives a relative change
of 6.56e-9 inside the sphere and obscures the sensitivity of the smaller
internal field. Mean subtraction is a diagnostic after the QUMOND solve.
It does not remove the external field from the equation.

The normalization change increased the initial density amplitude by
1.9322% and the whole-box RMS acceleration by 1.0172% in the zoom.
The uniform parent gives the same rounded ratio. This volume statistic
is dominated by the unrefined volume. It gives no bound on local AMR
errors, spatial convergence, or the rotation curve of an evolved disc.

The 19-field build shares 63 input files over seven levels with the
18-field run. Its seven additional maps match the refinement masks.
The initial audit checks inputs and the first 18-field gravity solves.
The separate step audit 1782088 depends on successful completion of
1781302, 1781331 and 1781562. It compares force norms, energy, gas mass
and tracer transport after the first step, including the paired LCDM
epoch check. No step result is assumed here.
