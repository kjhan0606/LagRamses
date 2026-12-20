# Test the pressure correction before inspecting either velocity profile

Follow the [same windows, geometry and beam](dwarf_beam_plan_2026-12-21.md).
Keep the velocity fields, error columns and cubes closed. Use the archived
H I maps and 104 pc halo estimator. Do not refit the Burkert cores.
The [constant dispersion calculation](dwarf_beam_2026-12-21.md) motivates
a sensitivity test. No probability distribution over these models is implied.

* Use σ(R) = (u+v)/2 + (v−u) tanh((R−m)/w)/2 in km/s. The two
  asymptotes independently take integer values from 6 to 10. Set m to
  the midpoint of the selected radial interval and w to half its span.
  Include both terms of R d(Σσ²)/dR divided by Σ at fixed gas height.
  Verify the derivative by finite differences and reproduce all original
  constant-dispersion predictions. Flag any invalid solution.
* For the acceleration contrast S compare circular speeds, raw projected
  centroids, the exact local correction, the correction with 8 km/s and
  the true density slope, and 8 km/s with the alternate smoothing scale.
  Check the effect of omitting the derivative of σ² alone. Report signs,
  paired gaps and overlap of the ranges over the full grid. Repeat for
  asymptotes within 1 km/s of 8.
* Compare shapes using all the original rings without correcting the
  centroids. For a QUMOND and a halo prediction form d = ln(V_Q / V_H).
  The smallest possible maximum absolute log speed difference after
  a constant rescaling is (max d − min d)/2. Record the closest pairs
  when all inputs match, when the baryons match but the dispersion and
  density smoothing may differ, and when all nuisance inputs can differ.
  In each case also give the minimum absolute S difference separately.
  Supply the actual curves for the closest shapes. These are distances
  on a finite grid. They do not set lower bounds for continuous fits.
