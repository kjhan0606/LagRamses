# RAR research checkpoint, 2026-12-18

The goal is to test whether spatially resolved baryonic structure can
distinguish QUMOND from a physically constrained Lambda CDM prediction.
The current calculations do not yet provide the full galaxy comparison.

## Independent targets and observational limits

- NGC 2403, NGC 7793 and DDO 154 are pilots for the analysis and numerical
  checks. They do not constitute an independent confirmatory sample.
- IC 1954 imaging predictions were evaluated without observed velocities.
  For one family of angular scores, the most favorable beam-correlated
  noise model still requires a per-ray standard deviation no larger than
  0.1533 km/s for a three-standard-deviation template gap using five rings.
  This is conditional on a circular speed of 120 km/s and the adopted
  templates and covariance. It is not an observational detection limit for a
  full velocity-field fit. See
  [the precision analysis](results/ic1954_precision_1777256/README.md) and
  [reference-frame tests](results/ic1954_frame_summary_1777066/README.md).
- For NGC 1672, a three-radius comparison used no observed velocities. A
  later web search exposed this analyst to a public rotation-curve summary.
  See [the kinematic exposure record](NGC1672_KINEMATIC_EXPOSURE_2026-12-18.md). With fixed stellar M/L = 0.5 and the specified halo
  population range, the current 384-grid outputs give minimum worst-radius
  speed differences of roughly 0.55–2.57 km/s across three geometries,
  when one NFW halo must fit all three radii. These are bounds on matching
  model predictions, not uncertainties on measured gas velocities or a
  test of a cosmological hydro halo. For the PHANGS geometry, the calculated bound does not establish a
  positive contrast separation when molecular-gas prescriptions differ
  between the two models. See
  [the model specification and assumptions](results/ngc1672_continuous_1777343/README.md)
  and the finer interval results in
  [summary.json](results/ngc1672_continuous_1777350/summary.json).
  A larger-box calculation and its follow-up are already queued as 1777329
  and 1777358. Geometry, gas uncertainty, beam effects, noncircular motion,
  and the higher-resolution result need to be assessed before inference.

## Zoom interpretation

The L14 calculation is a high-redshift development test, not a resolved
z=0 galaxy. The compact zoom IC has 31,772,728 high-resolution CDM particles
across the full box, not a measured count of particles in a selected galaxy.
The QUMOND and LCDM initial velocity fields differ, so a matched Newtonian
control is needed to isolate QUMOND's dynamical contribution. See
[the IC audit](results/peak_pilot_l14_1775743/README.md).
Halo membership, low-resolution contamination at the target epoch, force
convergence at the radii to be compared, and all requested hydro modules
remain to be established for a production galaxy.

Jobs 1777353–1777355 compare two hydrodynamic slope-reconstruction choices
on the same saved gas field. They do not themselves compare two grid
resolutions. They are chained to the L14 calculations and report a one-step
local gas-mass sensitivity, not a cumulative error or an evolved rotation
curve. The coarser-grid results and their limitations are documented in
[the parent-grid analysis](results/peak_sonic_radial_1777330/README.md).

## Decision for the next science comparison

Use the pending NGC 1672 box and resolution checks to determine whether its
predicted three-radius signal survives the numerical and baryonic choices.
For any independent holdout, fix the radii, geometry treatment, gas and
stellar mass uncertainties, halo prior, and statistic before inspecting
its kinematics. Compare the resulting
signal to a documented observational error and beam covariance. In parallel,
complete the linked high-redshift zoom checks. Neither the NFW comparison nor
the development zoom is yet an independently constrained hydrodynamical
Lambda CDM galaxy prediction.
