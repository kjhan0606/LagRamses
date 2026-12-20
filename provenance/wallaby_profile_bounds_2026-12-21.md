# How much rotation curve structure survives uncertainty in the H I distribution?

The [six-field experiment](wallaby_field_sensitivity_2026-12-21.md)
showed that changing the origin of the emission within the beam can
produce apparent structure in a smooth rotation curve comparison.
The [two-resolution check](wallaby_two_resolution_test_2026-12-21.md)
also found that improving the fit to integrated intensity can worsen
a projected velocity estimate. We therefore allow each galaxy to have
its own distribution of H I within a beam. The observed line profiles
and velocity maps remain blind.

## What changes in the fit?

We use the same positions, geometry, noise covariance, velocities,
beam response and integrated brightness for each prescription. Only
the relative contribution of gas to each line profile changes.
We compare two fits.

1. The original fit gives equal weight to a radial profile and the
   result of four brightness updates that conserve the flux in
   each half-beam annulus.
2. The extended fit gives these two profiles and a third profile
   equal weight. The third uses eight updates without fixing the
   radial flux. This case produced false detections in the earlier
   analysis. Its inclusion is exploratory.

We average likelihoods over profiles, signs of rotation and 1024
model draws independently for each galaxy. We then multiply the six
likelihoods for one common gravity law. To test for structure, we
average over the two gravity laws with equal weight. Our statistic
is the log ratio of this average for the physical curves to that for
the smooth controls. In the latter the logarithmic ratio of model
speeds follows a quadratic while the geometric mean stays fixed.
Structure shared by both curves may remain. This statistic concerns
the radial variation in the difference between models.

We follow the original split within each stellar prior. The first
512 draws after training calibrate the thresholds. The remaining
512 draws evaluate them. Random signs, noise and draw indices match
across treatments. We never pool the two priors. Each can use raw
draws assigned to a different split by the other prior.

## How does calibration handle six different galaxies?

We enumerate all 729 assignments of three profiles to six galaxies.
For each injected gravity law, the fixed-assignment procedure takes
the 488th smallest of 512 smooth scores for each assignment. It uses
the largest of these thresholds across assignments and laws. The
simultaneous procedure first takes the maximum over all assignments
within each smooth survey. It then takes the same order statistic
and uses the higher of the two thresholds for the gravity laws. A
detection requires strict exceedance. Under exchangeability of these
mock surveys with a fixed statistic, the latter construction bounds
the chance of a false detection for *any* of the assignments by
25/513. Earlier inspections of the same data informed the choice of
profiles. These trials cannot establish that bound for real galaxies.

We count a detection as stable if it occurs for every assignment of a
physical injection. We count a false detection if at least one assignment
of a smooth injection passes. The same surveys also test all 64 ways
to assign either of the two single-update profiles, with and without
the annular constraint. Neither single-update profile enters the fits
or sets a threshold. These 64 tests reuse the same noise and galaxies.

## Does the overall velocity scale distinguish the models?

For physical injections we also compare the two gravity laws directly.
For each law we take the minimum log predictive density over all 729
assignments within each of its 512 calibration surveys. For a given
assignment in the evaluation set we reject the law if at most 24 of
these minima lie at or below its log density. This lower-tail check
uses the same Gaussian normalization for every draw within a field.
We require odds of at least ten to one for the injected law, acceptance
of that law and rejection of its competitor for every assignment.
The check tests the full predicted spectra, including their velocity
scale. Its success need not imply sensitivity to local structure.

[Grammar 1796876](results/rar_p2_hifamily_1796876/progress.txt)
reproduced the reference log densities to absolute tolerance 10⁻⁸ for
both calibration endpoints and all five test profiles. The template
indices are disjoint from all other draws across both priors.
J123636 and J124531 share 200 and 309 indices, respectively, between
calibration for one prior and evaluation for the other. No such
overlap occurs within either prior. The two sets of percentages are
sensitivity checks on the same six galaxies.

We also evaluate the smooth controls against the same physical
templates and absolute thresholds. We keep the parent label of each
control. Agreement with it measures which differences persist after
smoothing the speed ratio. It does not identify a gravity law that
produces the smooth control.

## Measurements

[Grammar 1796904](results/rar_p2_hibounds_1796904/rates.csv)
recovered the previous false positive rates and detection rates for
the unrestricted eight-update test. We then froze the
[simultaneous thresholds](results/rar_p2_hibounds_1796904/cuts.csv)
of 2.602 and 2.295 for the extended fit. The table gives percentages
among 512 six-galaxy surveys for each prior and injected label. The
first two columns of results test structure across 729 assignments.
The last two require a successful comparison of the full spectra for
all 729 assignments, including the absolute check.

| Stellar prior | Parent | Any false detection | Stable detection | Full curves | Smooth controls |
|---|---|---:|---:|---:|---:|
| Constant SFR | QUMOND | 2.15 | 10.55 | 88.67 | 87.89 |
| Constant SFR | NFW | 3.13 | 18.55 | 93.36 | 89.84 |
| Formed mass | QUMOND | 3.52 | 8.40 | 93.75 | 91.80 |
| Formed mass | NFW | 4.30 | 17.19 | 93.95 | 90.04 |

We varied the calibration and evaluation indices independently in
2000 paired bootstrap samples, recomputing the simultaneous cut.
The [intervals](results/rar_p2_hibounds_1796904/bands.csv) describe
Monte Carlo uncertainty conditional on the galaxies and training
library. For example, the NFW false detection rate under the formed
mass prior spans 1.76–7.23 per cent at the 2.5th and 97.5th percentiles.
The measured rate falls below five per cent but the test cannot establish
that level of control on new data.

At the same simultaneous calibration rule, adding the third profile
[raises the stable detection rate](results/rar_p2_hibounds_1796904/change.csv)
for QUMOND by 7.42 and 6.25 percentage points. It also raises the
false detection rate by 1.37 and 2.73 points. For NFW the gains in
stable detection are 3.13 and 3.32 points. The interval for the second
gain includes zero. The 64 single-update assignments yield stable
detections in 19.34 to 25.39 per cent across priors and labels.

For [physical inputs](results/rar_p2_hibounds_1796904/gravity.csv),
the predictive density ratio alone exceeds ten in favour of the
injected model in every survey for every assignment. For the smooth
controls only one survey loses this property. Absolute fit and
rejection of the competitor impose a stronger condition. For example,
under the formed mass prior with an NFW parent, smoothing removes
22 successes and adds two. At least one assignment fails both
absolute checks in 6.05 per cent of physical surveys and 9.96 per
cent of smooth surveys in this case.

## Allowing all five profiles in every field

[Grammar 1796910](results/rar_p2_hiunion_1796910/union.csv) kept the
extended fit and the previous thresholds. We summed the log densities
in two groups of three fields and combined all 125 choices for each
group. This calculation reproduced the counts for the two earlier
sets separately. The additional 14,832 assignments combine endpoint
and intermediate profiles in the same survey. The rank argument
for the original thresholds does not extend to these new assignments.

The counts below use 512 surveys per row. Each decision covers all
15,625 assignments. Each survey contributes at most once per column.
The first result counts any false detection. The other three count
success on every assignment.

| Stellar prior | Parent | Any false detection | Stable detection | Full curves | Smooth controls |
|---|---|---:|---:|---:|---:|
| Constant SFR | QUMOND | 12 | 53 | 453 | 450 |
| Constant SFR | NFW | 16 | 94 | 478 | 459 |
| Formed mass | QUMOND | 18 | 43 | 480 | 470 |
| Formed mass | NFW | 23 | 87 | 481 | 461 |

Extending the set changes each count of false detections or stable
detections by at most one survey. The overall difference between the
two prescribed models survives smoothing in most trials. The local
departures from the smooth speed ratio are much harder to recover.
Consequently a strong preference between full spectra cannot establish
that either law predicts the observed local variation in acceleration.

This comparison uses a prescribed NFW family. It does not cover
the range of halo response in cosmological simulations. The
[independent halo experiment](wallaby_m11q_spectra_2026-12-21.md)
illustrates how a strong relative preference can accompany poor
absolute fits. The next comparison should test local structure with
independent hydrodynamic haloes and a common treatment of H I.
Do not release target velocities on the strength of the template
classification alone.
