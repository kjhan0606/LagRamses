# RAR direction review with Astra, 16 December 2026

Astra reviewed the pilot summaries after the [earlier covariance review](../hgcov_1762568/README.md). This is a recommendation for the next test. It does not change the original selection or turn a pilot into a blind test.

## What the pilot can discriminate

In DDO 154 synthetic observations the [two local bends](../ddmock_1762644/README.md) passed none of 48 settings. The [projected slope](../ddslope_1762673/README.md) passed all 48 nominal comparisons against fixed NFW anchors. These settings reuse one galaxy. With pooled training and joint shifts in mass and concentration the slope passed 144 of 192 settings. We chose this statistic after inspecting the pilot.

A [flexible coreNFW fit](../ddimit_1762729/README.md) approached the synthetic QUMOND speeds to 0.794 km/s RMS inside the fitted interval and missed by 3.525 km/s RMS elsewhere. Several fitted parameters reached their bounds. The [energy estimate](../ddwork_1762752/README.md) for this example requires 3.64 percent of the reference supernova budget assuming 40 percent stellar mass return. This estimate leaves the abundance of such cores and the actual feedback coupling undetermined.

## Recommended decision before opening independent velocities

1. Constrain halo mass and the energy available for core formation using independent data on stellar populations and their formation history. Keep the radial bends as a secondary diagnostic. Freeze the slope definition, radial support, selection and recovery rule on the pilots.
2. Test both directions of recovery with measured noise covariance, beam effects, gas motions and an independently constrained halo population. The pilot rule requires at least 80 percent correct and at most 5 percent incorrect in each direction, counting abstentions in the denominator. Report failures as well as successes.
3. Continue the Group 480 resolution comparison. Check shear and radial force separately. The [two-step gas test](../g480_thermal_1763124/README.md) ended at redshift 80.45 before star formation. It cannot validate late feedback, core formation or a galaxy rotation curve.
4. If physically allowed Lambda CDM halos reproduce the held-out slopes within uncertainty, withdraw any claim of a unique QUMOND slope. If QUMOND fails the same test under independent baryonic constraints, report that failure for the specified model. Overlapping predictions limit this statistic's reach. They do not establish equivalence of the theories.

A discovery claim requires independent observations that distinguish the predictions after these checks. No independent velocity data were opened for this review.
