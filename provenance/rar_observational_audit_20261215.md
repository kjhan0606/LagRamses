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

## Conditional mock classification for a frozen six-ring pair

[Recovery scorer](tools/rar_pair_recovery.py) implements one branch of
the release decision. Use the existing [pair selection](tools/rar_one_pair.py)
with inputs constructed without the test velocities. All model and
recovered profiles must represent the same observable, geometry and
radial support. Do not mix projected streaming velocities and circular
accelerations. Registration and evaluation are separate operations.

    python rar_pair_recovery.py DATA LOCK FAMILY ROSTER PLAN
    python rar_pair_recovery.py DATA LOCK FAMILY PLAN REPORT --recoveries RECOVERIES

ROSTER is a JSON list with id, noise_id, scenario and truth strings.
Include qumond, halo and smooth_null in every scenario. Give each
independent realization a unique identifier and noise identity.
Archive the plan, code revision, inputs, scenario definitions and
generator configuration before recovery. With no selected pair
supply JSON null as FAMILY. Retain the planned trials as abstentions
or documented failures. Keep the truth roster away from the fitter.

RECOVERIES contains plan_sha256 from rar_one_pair.fingerprint and
records keyed by every trial id. Each record contains either a
nonempty failure reason under failure or total_m_s2 mapping every
case to a recovered total acceleration array in the original ring
order. No missing trials, repeated keys or replacement realizations
are allowed. Trial outcomes are evaluated without consulting truth.

First require signed clearance of the complete supplied family.
For each case subtract the scalar reference from the recovered log
acceleration using the frozen weights. Require agreement within
the registered half width in every case. For a halo decision one
named model must satisfy all cases. Abstain when neither prediction
passes. Count a nonpositive selected acceleration as failed recovery.
Record the fraction of all planned trials in each of four outcomes
by scenario and injected class. The two cross-class rates measure
the two error directions. Either label on smooth_null is a spurious
decision. Report failure and abstention alongside decision coverage.

Distinct labels cannot prove statistical independence. Verify seeds,
cube generation, held-out nuisance settings and training separation
externally. The scorer conditions on a fixed baryonic selection.
Varying the baryonic input requires new registrations and a separate
end-to-end search calibration. No observed validation velocities have
been opened for this implementation. Synthetic software tests supply
no empirical error rates or permission to unblind.

## Shared Gaussian noise benchmark

    python rar_pair_gaussian.py DATA LOCK FAMILY OUTPUT --noise-scale 1

Condition on the frozen six rings and assume one Gaussian perturbation
of the weighted log acceleration shared exactly across reductions.
The scale multiplier changes the injected standard deviation while
keeping the registered decision width fixed. For each possible truth
and target, subtract the truth contrast from the target in each case.
Intersect the intervals around those differences with the registered
half width. A halo decision accepts the union of the resulting intervals
over named haloes. Taking a union before the intersection would allow
a change of halo between reductions. Integrate the Gaussian density
over merged intervals to avoid counting repeated predictions twice.

Report both error directions for each supplied halo, the largest
halo-to-QUMOND probability and abstentions. A zero residual represents
the scalar reference in the selected contrast only. A smooth galaxy
need not produce zero residual after projection and recovery.
For a separated family at one standard deviation and unit noise
scale, QUMOND self-recovery is erf(1/sqrt(2)), about 68.27 percent,
regardless of the number of perfectly correlated reductions. The
remaining probability includes abstentions and possible wrong labels.
This limit checks the scorer under idealized noise. Empirical error
rates still require blinded mocks including failures, joint geometry
errors, differing responses and selection on noisy baryonic maps.
