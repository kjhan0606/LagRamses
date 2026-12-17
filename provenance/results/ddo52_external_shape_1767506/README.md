# DDO 52 rotation-curve shape with a prescribed external field

Grammar job 1767506 completed in 1 s with exit code 0. It recomputes
three-ring force-equivalent circular speeds and the Paper I shape
statistics from the archived periodic fields, fixed ring radii, and the
already accessed published DDO 52 circular speeds and errors. The job
writes no snapshots and solves no new gravity fields. The QUMOND model
retains the same baryonic maps and fixed viewing geometry across the
external-field cases. The external vectors are Newtonian inputs to
QUMOND, not measured environmental accelerations. The NFW comparison
uses the original nominal halo and zero imposed external field.

For the natural-weighted map, the zero-external-field QUMOND outer-to-
inner speed ratio is 1.95866. An imposed Newtonian external field of
0.01 a0 changes the ratio to 1.89709 along the disc normal and 1.90227
along the positive major axis. The interval inflation T falls from
1.52955 to 1.33380 and 1.35055, and the independent-error log-shape
distance falls from 2.17767 to 1.91223 and 1.93262, respectively.
The fixed nominal NFW prediction has T=0.53005 and D_shape=0.81038.
For the smaller 0.001 a0 field the QUMOND ratio increases slightly in
both directions for the natural map. The robust map and all exact
values are retained in `shape.json`.

With the adopted simple interpolation function, Newtonian uniform-field
magnitudes 0.001 a0 and 0.01 a0 correspond to MOND-equivalent magnitudes
0.0321267 a0 and 0.105125 a0, respectively. The values are not an
independent measurement of DDO 52's environment. The analysis holds
stellar mass, gas geometry, pressure correction and the NFW assignment
fixed. T is a minimum common inflation of marginal speed intervals, not
a p-value. D_shape uses independent linearized errors, not the real
velocity covariance. The shape comparison is retrospective and cannot
identify a gravity law or establish the isolated-boundary solution.

The source script is `provenance/tools/ddo52_external_shape.py` at the
revision in `revision.txt`. `artifacts.sha256` verifies the original run
layout under `/gpfs/kjhan/RAR_QUMOND/analysis/ddo52_external_shape_1767506`.
`archive.sha256` verifies the compact copy from the repository root.
