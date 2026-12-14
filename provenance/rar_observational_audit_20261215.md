# Observational RAR audit, 15 December 2026

Review baseline c9a5e3f and common manuscript ea1ee5d.
Astra inspected the analysis and pilot evidence. AGY supplied an
independent methods critique from general public knowledge only.
AGY received no manuscript, code or pilot data. No held-out velocities
were requested. The recommendations below distinguish project evidence
from proposed tests.

## Astra findings

1. The mass envelope in [the analysis](tools/ngc2403_excess.py) correctly
uses concavity in enclosed volume. In [NGC 2403](results/ngc2403_excess_1748438/README.md)
a separate spherical density profile for each M/L reproduces the QUMOND
speeds at 64 radii within 0.020 times the quoted errors. Report the result
separately from fits to data. The allowed profiles have no abundance or
phase-space prior. Error multipliers are deterministic tolerances.
2. No pilot pair in the NGC 2403 test passes 0.03 dex. Only one passes
0.05 dex. Both nominal predictions miss the measured range at M/L 0.5.
Geometry changes the velocity scale while the mass map stays fixed.
The example cannot validate a universal sign rule.
3. The DDO 52 ranking reversal is a calibration result. Thirty-six pairs
share one galaxy. Windows centred on published velocities cannot validate
a blind test. [Common channels](tools/ddo52_profile_forecast.py) address
selection but leave the geometry, line widths, covariance and streaming
model conditional. Gaussian error bounds need independent recovery tests.

## AGY methodological risks and project cross-check

The highest priority is recovery from mock H I cubes through the same
tilted-ring measurement. Vary warp, pressure, beam, correlated noise,
and noncircular flow. Compare both sides and fixed versus free angles.
Propagate common geometry and mass-map uncertainties through the matching
step. Run a smooth null through the entire search to calibrate spurious
bends and multiple comparisons. Include feedback-modified haloes and
independent environmental constraints on QUMOND external fields.

The [DDO 52 record](ddo52_hi_injection_recovery.md) already documents
mask and pressure controls, an incomplete free-angle fit and a paired
injection pipeline. Shared noise isolates the shift within a pair.
Separate noise realizations and held-out physical scenarios are needed
to estimate classification errors. Keep failed recoveries in the
denominator. The 108 arcsec line width remains unresolved in the fixed
fit. Mask coverage alone cannot diagnose the cause.

## Release decision

Before opening validation velocities, record the sample and exclusions,
tolerance, radial windows, statistic, nuisance ranges, covariance model,
and the rule for choosing either prediction or abstaining. Report both
misclassification directions, abstentions, failures and coverage on
independent mocks. Keep the pilot results in Paper I. Reserve a gravity
claim for a reproducible independent signal surviving realistic halo
and observing controls. NFW alone cannot represent the cosmological
population. No blinded test was performed in the audit.
