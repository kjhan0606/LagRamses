# Can projected gas velocities identify reliable circular speeds?

The [selection plan](fire_kinematic_selection_plan_2026-12-21.md) was committed
in d827be04 before we read the additional gas velocities. We had already
examined the halo mass profiles. The [two pilot galaxies](fire_native_kinematics_2026-12-21.md)
motivated the test. We added three systems from the same FIRE-2 Core release.
We checked the mass of each component every 10 pc out to 20 kpc against the
earlier spherical profiles. The compressed apertures remain on GPFS.
The records for [m11h](results/rar_fire_expand_1797055/),
[m11d](results/rar_fire_expand_1797056/) and [m11b](results/rar_fire_expand_1797057/)
include source file identifiers, byte ranges, mass checks and hashes.

## Selection from the projected maps

[Grammar 1797071](results/rar_fire_regularity_1797071/) measured the gas
velocity field at eight azimuths per galaxy. We weighted the gas mass by
the neutral fraction. The projection assumes the correct centre, inclination,
systemic velocity and line of nodes. The ten-kpc gas angular momentum
sets the axis. The selection uses only intensity and line-of-sight velocity
at that fixed geometry. All 1,920 pairs of fitted speeds from the pilot
maps agree with the earlier calculation. Synthetic tests cover sign
reversal, one-sided coverage, counterrotation and noncircular motion.

At 1 kpc beam FWHM and 50 pc pixels, only m11b meets the regularity criteria.
It passes for all eight azimuths. With the relative RMS limit tightened
from 0.20 to 0.10, six views pass. Relaxing the limit to 0.30 adds four
views of m11h. We use the original 0.20 limit for the main comparison.
The only independent example of a regular disc in this sample is m11b.

## Gravity comparison

[Grammar 1797072](results/rar_fire_morefield_1797072/) used the same
three-dimensional gravity solver as the pilots. We calculate Newtonian
gravity from all matter and solve QUMOND for the same stars and gas.
Both calculations use a 20 kpc spherical aperture. We sample the midplane
at 256 azimuths per radius. We check both grid refinement and a change in
periodic box size at a fixed Gaussian smoothing length of 0.25 kpc.
These checks do not constrain mass outside the aperture or demonstrate
convergence of the original simulations. The speed fit assigns one
receding side to each view. The comparison allows individual rings to
counterrotate. This changes the pilot ring selection, which previously
required positive intrinsic azimuthal speed.

[Grammar 1797080](results/rar_fire_compare_1797080/summary.csv) compared
both fields on exactly the same supported rings for each line of sight.
Each speed entry below is the median across eight views of the RMS
difference in km/s. The last column counts the views with smaller RMS
for QUMOND. All forty views have enough rings for this comparison.

| Host | Regular views | Total gravity | QUMOND | QUMOND closer |
|---|---:|---:|---:|---:|
| m11i (pilot) | 0 | 18.08 | 33.60 | 0 |
| m11e (pilot) | 0 | 51.75 | 50.30 | 8 |
| m11h | 0 | 13.97 | 18.71 | 0 |
| m11d | 0 | 22.27 | 35.43 | 1 |
| m11b | 8 | 5.05 | 10.14 | 0 |

![Projected rotation and gravity in five FIRE galaxies](results/rar_fire_compare_1797080/kinematics.png)

The left panel shows the residual of the fitted velocity field relative to
the fitted LOS amplitude. The dotted line marks 0.20. The right panel
shows the median and full range of the fitted speeds in m11b. We exclude
0.75 kpc because grid refinement changes the force by 5.78 per cent.
The [force table](results/rar_fire_compare_1797080/force_checks.csv)
gives the individual tests. The 19 remaining rings span 1.25 to 10.25 kpc.
For m11b all fitted velocities are positive. Taking medians first over
radii and then views gives −0.051 dex for log10[(Vfit²/R)/g_total].
The corresponding median log10(g_Q/g_total) is −0.276 dex. These are
supplementary diagnostics. The gas in the simulated galaxy evolved in ΛCDM.

## Resolution can change the apparent ordering

| Beam FWHM (kpc) | Regular views of m11b | Total RMS | QUMOND RMS | QUMOND closer |
|---|---:|---:|---:|---:|
| 0 | 8 | 4.41 | 10.61 | 0 |
| 1 | 8 | 5.05 | 10.14 | 0 |
| 2 | 8 | 6.73 | 9.02 | 2 |

At 1 kpc the [individual differences](results/rar_fire_compare_1797080/comparisons.csv)
in RMS at 45° and 225° are only 0.64 and 0.01 km/s in favour of the total
field. At 2 kpc the differences favour QUMOND by 1.12 and 1.81 km/s.
Both pixel sizes give the same counts. The median relative velocity
residual falls from 0.080 to 0.064 as the beam broadens. Smoothing makes
the field appear more regular even as the error against total gravity
increases. The calculation smooths the projected gas moments and compares
the recovered speeds with intrinsic circular speeds. It does not fit
two beam-convolved dynamical models to a spectral cube.

The regular system has the smallest typical speed error in this sample.
One galaxy cannot establish the reliability of the selection. The eight
directions share the same mass distribution and gas motions. In future
tests, pass both model predictions through the same beam and velocity
estimator before judging the ordering. Keep the observational targets
blind until that procedure has been validated. These external simulations
lack the planned AGN feedback. The result describes a measurement bias
and does not resolve the comparison of self-consistent cosmologies.

For archival verification, local.sha256 checks the compact files.
The final job log is gzip compressed losslessly. The full artifacts.sha256
refers to the original files in the Grammar analysis directory.
