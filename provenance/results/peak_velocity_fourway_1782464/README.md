# Density, acceleration and compression in the velocity controls

Grammar job 1782464 ran revision `951e2cc3` against existing pilot QUMOND
and Newtonian-baryon checkpoints. The source and artifact manifests passed.
The analysis uses the common tagged L14 cube at the eighth checkpoint,
retaining a 96³ interior for the 1-, 4- and 16-cell centred derivatives.
It checks the density and both vector fields at the same cells and converts
the stored peculiar velocity and acceleration using the snapshot units.

The pilot deliberately sets each exchanged state equal to its corresponding
original state. As expected, all four-way interaction fields and their RMS
values are zero. A linear-vector analytic check tests divergence at all three
step sizes, and a separate analytic field tests the signed interaction and
projection. This verifies the code path and the null construction; it does
not provide a measurement of the effect of exchanging velocities.

The reported per-component roundoff scale covers the final subtraction only.
It is not a bound on input quantization, finite differences, the Poisson
solver or parallel reproducibility. Small signals need to be assessed against
those effects. Correlations with a zero denominator are reported as null.

Grammar job 1782473 is scheduled after successful exchanged QUMOND 1782431
and Newtonian 1782432 runs. It will form `(Q_swap-N_swap)-(Q_original-N_original)`
before summarizing each density, velocity, acceleration and divergence field.
Its results describe a short-time sensitivity in a baryon-only model; they do
not by themselves isolate a force law from hydrodynamics or compare observed
galaxies with ΛCDM. No new simulation snapshots are produced by this analysis.
