# Zero-slope L8 control

Grammar 1756212 used runner 7e8fd5a and binary d8827b5. The sole namelist
change from the [failed calculation](../qumond_liveeight_1756061/failure.md)
was slope_type=0. All eight 0.05 steps completed with the energy checks
enabled and no snapshots or backups. This control suppresses spatial
slopes throughout the box and can diffuse the imposed density jump.
It diagnoses sensitivity to reconstruction. It is not a production
method or a converged prediction. Input and diagnostic manifests refer
to the retained GPFS directory given in output_policy.txt.
