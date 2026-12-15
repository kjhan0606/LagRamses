# Initial baryon transfer at redshift 99 on candidate zoom meshes

Grammar job 1758428 completed the baryon-only GR transfer probe with CAMB 1.6.5. The archived output describes the assumed background. The initial perturbations remain a numerical input to a phenomenological QUMOND calculation. The job generated no galaxy initial conditions, particle snapshots or nonlinear MOND forces.

## Consequence for a zoom

Keep the sampled tables limited to diagnostics. For the padded level 12 lattice of 1368 cells per side, doubling the number of transfer samples per logarithmic interval from 256 to 512 changes the predicted density, velocity convergence and Fourier velocity by 58.50%, 92.14% and 92.65% in the highest band, 445.759 to 891.519 h/Mpc. The relative residual is the norm of the difference divided by the norm of the second field. The signed transfer comparison uses the discrete mode multiplicities and a primordial tilt of 0.965. Small absolute amplitudes can give large relative changes. A measure of the change in galaxy-scale forces would require an evolved realisation.

The summary labelled `tolerance` changes both IntTolBoost from 1 to 1.2 and the initial DVERK minimum step to 1e-9 Mpc in the second run. Both runs use the adjusted tight-coupling restart. The combined changes give 10.22%, 10.78% and 10.51% in the same band. The seven sparse verification rows match the dense run to the saved precision. Agreement of those rows checks the restart implementation only.

## Files

`comparison.json` holds the band statistics. `probe.py` specifies the weighting, interpolation and lattice geometry. Each of the three case directories contains settings and sampled fields. Run `sha256sum -c local.sha256` in the archive to check the copied files. The original `parents.sha256` and `binaries.sha256` refer to the retained Grammar workspace. The checks there passed before copying.
