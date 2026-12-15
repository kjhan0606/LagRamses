# Group 434 pre-collapse hydrodynamic evolution

Grammar 1752802 completed in 58 min 54 s with eight MPI ranks. The earlier launch record identifies the build and startup comparison. No snapshots or backups were written. Three coarse updates and 24 L12 intervals took the run from z = 99 to 72.5090. See [the synchronized audit](zoom/audit.json) and [log](zoom/run.log.gz). Decompress the log in a scratch copy of zoom before checking artifacts.sha256.

The first update matched the verified startup. From the first synchronized post-cooling inventory to the third, relative drift was −6.44e−15 for gas and −6.28e−14 for dark matter. The particle count stayed at 75,559,226. The final main-step diagnostics gave mcons = −1.24e−15 and econs = 0.00303. The run used FFTW at L8 with refined multigrid solves. The log passed the convergence and nonfinite checks. Cooling and heating contributed over 1,452,659,889 cumulative cell updates with zero nonfinite updates.

Star formation and enrichment were enabled but there were no births or metal production. AGN, dust and radiative transfer were off. This test covers early thermal evolution before collapse. It cannot validate feedback, galaxy resolution, or a present-day rotation curve.

## Independent elapsed time check

Grammar 1753477 failed while reading a 56-byte extended IC record as 52 bytes. Grammar 1753482 corrected the reader and completed without rerunning the simulation. The [48 intervals](clock/elapsed.json) use the exact flat matter plus Lambda age at each logged scale factor and the initial IC scale factor. The comparison uses the solver's Mpc conversion and validates integration conditional on those scale factors. It does not independently test the expansion history.

The integrated time was 10.09707936 Myr compared with 10.09713195 Myr analytically. Relative total error was −5.21 ppm and the largest absolute interval error was 0.0270 percent. Using the final scale factor throughout each coarse interval would overestimate its duration by 10.70 to 10.71 percent. This comparison concerns elapsed time alone. It does not measure the corresponding gas temperature error.

Check results.sha256 inside clock. The linked artifacts.sha256 covers the zoom files. The failed reader left no scientific results.
