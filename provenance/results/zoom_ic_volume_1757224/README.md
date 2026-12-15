# Local CDM volume at two starting epochs in Group 434

Grammar 1757224 used e9ece802 on 2,196 common parent blocks. The mask and coordinate digest agrees at both epochs. Each sample contains the same 8,753,478 finest-level cubes with all eight vertices in the trace, including those that span parent boundaries.

| Start z | Minimum oriented tetrahedron ratio | Minimum vertex Jacobian | Smallest cube lower bound | First percentile of cube bounds |
|---|---:|---:|---:|---:|
| 49 | 0.124780 | 0.136474 | 0.124780 | 0.422357 |
| 99 | 0.419258 | 0.432573 | 0.419258 | 0.670127 |

At each epoch all 210,083,472 normalized tetrahedral volumes are positive. These overlapping configurations sample the six paths around each of four main diagonals per cube. The [code](../../tools/zoom_ic_volume.py) reads the GRAFIC CDM displacement with the slab reader's binary32 normalization. Each column of the trilinear deformation gradient is a convex combination of the four deformed edges parallel to its original axis. Multilinearity bounds its determinant below by the smallest determinant of the 64 triples of directed edges. Each cube has a positive lower bound at both epochs. The [tests](products/checks.txt) include a reflection, a collapse, a translation, a shear and comparison to direct volume ratios.

The [earlier gas and displacement checks](../lcdm_g434_enclosing_z99_1746560/README.md) found 34 marked cells with nonpositive gas density outside the trace at z = 49 and none at z = 99. The large absolute CDM shifts at z = 49 coexist with positive local orientation in the trace. The z = 99 start leaves more margin. The test addresses only this interpolant inside the sampled domain. Global overlap, later shell crossing, AMR boundary forces and [negative gas internal energy during evolution](../g434_negative12_1755425/README.md) remain separate questions.

[Volume measurements](products/volume.csv) · [Inputs](parents.sha256)
