# Particle deposition width at fixed positions on a 256³ mesh

Grammar 1756430 (652697d3) uses [the half-step trajectory](../qumond_timefields_1756436/README.md)
at completed step 14. The next phase-zero ledger provides incoming
gas densities. Its cell IDs, levels and forces match the published
gravity state. The sample contains 107952 stars and one physical sink.
The top hat width applies to both species. Gas is frozen on its native
leaves and copied to the uniform mesh. We hold all particle positions
and masses fixed, with no time integration.

Each axis-aligned translated cube is a trilinear mixture of eight
integer-aligned cubes on the uniform mesh. A periodic sliding sum
computes exact volume overlaps for these dyadic widths. The code
checks total particle mass at each width. Averaging the broad
deposition back over native leaves reproduces the compiled total
density with maximum absolute difference 5.68e-13 in code units.
The uniform solve retains variations inside coarse leaves. Its broad
field need not equal the compiled AMR field.

| Side in L8 cells | Deposited mass inside central cube | Newtonian change | QUMOND change |
|---|---:|---:|---:|
| 32 | 0.000697 | 0 | 0 |
| 16 | 0.002384 | 2.053% | 1.957% |
| 8 | 0.003800 | 3.413% | 3.245% |
| 4 | 0.004674 | 3.853% | 3.659% |
| 2 | 0.005138 | 3.979% | 3.778% |
| 1 | 0.005553 | 4.042% | 3.838% |

Each change is the relative norm of changes in eight subcube
acceleration vectors compared with the same law at 32-cell width.
The Newtonian field uses baryons only. Both fields respond to the
same redistribution. This is a force diagnostic on a synthetic
counterflow. It cannot measure a galaxy RAR or validate the
[rejected narrow-cloud evolution](../qumond_eightnarrow_1756394/README.md).

[Measurements](widths.csv) · [Vectors](vectors.csv)
