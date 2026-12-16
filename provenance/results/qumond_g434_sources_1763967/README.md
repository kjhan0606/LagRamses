# First Group 434 step with tracer-based adaptive refinement

Grammar job 1763967 starts the full baryon-only QUMOND zoom at redshift
99 on 16 CPU ranks. The verified initial mesh contains 72,006,460
leaves on levels 8 through 12. The run advects the initial level tag
in hydro slot 18 and enables adaptive refinement up to level 13.
The gas-mass criterion is eight mean gas cell masses at each level.

The completed first step retains 72,006,460 leaves and records no
topology changes. No level 13 grid is created in the step. Both
Poisson residuals remain below 1e-9. The gas mass matches the fixed-geometry comparison at the recorded
precision. The final rms accelerations differ by approximately 1.01e-10
in relative terms. The short
test shows the initial zoom survives the first adaptive call.
It does not show how the tag follows a collapsing overdensity or
that the existing mesh can resolve a galaxy.

The application wrote no snapshots or backups. The effective
namelist and all receipts are stored next to this report.
