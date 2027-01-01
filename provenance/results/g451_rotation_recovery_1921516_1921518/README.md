# G451 rotation analysis on Grammar

The [common-plane job](../g451_same_plane_1919689/) exited while
[loading the compiler](module_failure.txt). The comparison uses Python
and two saved hydrodynamic outputs. The same module command appeared
in the [proper radial velocity analysis](../g451_proper_rotation_1919726/)
and in the child script selected by the [redshift-29 registrar](../g451_rotation_z29_1919769/).
We removed that command from the two scripts. The measurement code and
inputs match the previous revisions byte for byte.

| Previous job | New job | Input | CPU and memory | Maximum time |
| --- | --- | --- | --- | --- |
| 1919689 | 1921516 | Two gas fields at redshift 58.832 | 2 CPUs, 3 GiB | 10 min |
| 1919726 | 1921517 | Redshift-39 profiles after 1914530 | 1 CPU, 1 GiB | 5 min |
| 1919769 | 1921518 | Register the redshift-29 analysis after 1914530 | 1 CPU, 1 GiB | 5 min |

We checked the isolated Python imports on Grammar. The [nine tests](extent.tests)
of radial velocities and rotation intervals and [three tests](z29.tests)
of the redshift-29 registration passed. The [scheduler](live.txt)
confirmed that the two pending replacements follow the same parent.
Neither predecessor had dependent jobs and both had zero runtime.
The stored copies of all three scripts matched the [submitted files](receipt.sha256).
No job adds a snapshot or changes a hydro integration.

These analyses use the original level-12 calculations. The common-plane
comparison tests how the choice of sampling plane affects the inferred
acceleration before star formation. The later measurements use radial
velocities at proper separation to test where the gas streams around
each density peak. The paired high-resolution outputs remain pending.

The submission directory is
`/gpfs/kjhan/RAR_QUMOND/analysis/g451_rotation_recovery_uXEkN1N6`.
