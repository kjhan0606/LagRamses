# Can one constant reproduce the local QUMOND acceleration vectors?

Grammar 1778806 used the 343 [compensated accelerations](../peak_fixed_pc_1778776/)
at a = 0.01007596192292711. For each radius and resolution, stack the three
components at every centre into Q and N. N is the Newtonian baryon control
with the same initial conditions as Q. The least-squares coefficient is
Q·N/(N·N). We checked its relative residual norm against the sine of the
angle between the stacked vectors. We also reproduced the rms ratios
and cosines from the earlier analysis.

| Radius (pc) | L14 rms ratio | L14 coefficient | L14 relative residual | L13 relative residual | Change in Q−N |
|---:|---:|---:|---:|---:|---:|
| 365 | 6.84376 | 6.41474 | 34.849% | 34.825% | 0.0522% |
| 729 | 6.84375 | 6.41473 | 34.849% | 34.825% | 0.0518% |
| 1000 | 6.84374 | 6.41472 | 34.849% | 34.825% | 0.0514% |

The final column divides the norm of the L13 minus L14 change in Q−N
by the L14 norm of Q−N. All windows share one early peak and one outer
radius. A single coefficient can miss both directional differences and
spatial variation in amplitude. The residual does not test a spatially
varying acceleration law, discriminate against LCDM or measure a velocity
offset in a rotating galaxy.
