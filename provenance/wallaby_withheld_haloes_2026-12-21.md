# Spectral predictions for a halo outside the model set

The [single-halo experiment](wallaby_m11q_spectra_2026-12-21.md)
showed that the likelihood ratio can favour NFW even when neither
NFW nor QUMOND describes the spectrum. Here we ask how often an
additional halo from a hydrodynamic simulation resolves this problem.
The target is still the pilot WALLABY J124433−021916. Only the
brightness data, geometry and assumed noise enter the mock observation.
We have not used the observed rotation data.

## Common support and withheld haloes

We combine the spherical dark matter fields of
[m11q](results/rar_fire_qmass_1795685/),
[m11i](results/rar_fire_profile_1795254/) and
[m11e](results/rar_fire_profile_1795255/) with the same baryons.
Their stellar masses are 0.373, 0.919 and 1.373 billion solar masses.
For each pair we require agreement within 0.3 dex between the
photometric estimate and **each** simulated stellar mass at the same
distance. The three-halo comparison imposes all three constraints.
The stellar mass enters selection even for the withheld halo.
The dark matter profile of that halo enters only the injection and
a separate calibration check for its own model.

We use radii up to 20 kpc. No low-resolution particle lies within this
sphere in any donor. The m11i census is clean only to 27.26 kpc.
We require positive squared streaming speeds and adequate spectral
coverage for every member of each set. We use disjoint template,
calibration and test indices. We require at least 40 indices in
each split for the exploratory comparison. We do not pool the sets
because they overlap and condition on different distributions of
distance. The number of mock spectra does not count galaxies.

The halo likelihood assigns half the weight to NFW and splits the
other half equally among the available simulated profiles after
excluding the test halo. These weights define a sensitivity test.
We give the two gravity hypotheses equal prior odds. We report
absolute fit separately. For each available model we use the same
lower-tail rank check at 5% as in the original experiment. We count
how often all available models fail. Adding a model can only reduce
this count, so the size of the reduction is the useful diagnostic.

## Results with one halo withheld

[Grammar 1796883](results/rar_p2_halos_1796883/limits.csv) found
common support only under the constant SFR prior. No pair passed
the joint mass and radius cuts for the formed mass prior. We did not
weaken the cuts. All selected draws passed the speed and window checks.
The [replay](results/rar_p2_halos_1796883/replay.csv) reproduced
the previous m11q monopole log densities within 2.2 × 10⁻¹³.

The table gives [rates](results/rar_p2_halos_1796883/rates.csv) in per cent
for the three annuli with seven spectral weights per annulus. The
first two models are always QUMOND and NFW. The added profiles enter
with their original masses and radial scales. The last column replaces
the available templates with the actual generating family only for a
separate check on the calibration.

| Injected | Added | Tests | Halo odds ≥10:1 | All rejected | Generating family rejected |
|---|---|---:|---:|---:|---:|
| m11q | m11i | 176 | 98.30 | 18.75 | 2.84 |
| m11i | m11q | 176 | 99.43 | 26.70 | 3.41 |
| m11i | m11e | 197 | 100.00 | 23.86 | 1.52 |
| m11e | m11i | 197 | 100.00 | 14.21 | 1.52 |
| m11q | m11i, m11e | 47 | 97.87 | 0.00 | 0.00 |
| m11i | m11q, m11e | 47 | 100.00 | 12.77 | 0.00 |
| m11e | m11q, m11i | 47 | 100.00 | 2.13 | 0.00 |

The m11q and m11e pair shares exactly the same distance cuts as
the triple. Across all nine comparisons, adding other FIRE profiles
resolved zero of the joint QUMOND and NFW failures for the three
annuli. In the two larger sets, dropping the innermost annulus
reduced the failure rates to 1.52–8.63%. The shorter vector also
changes the noise and the calibration. These comparisons do not
locate the cause of a failure in a particular annulus.

## Does a quadratic approximation suffice?

For the second experiment we pair QUMOND with each halo separately.
Both models in the pair now enter the templates. This measures the
ability to detect departures from a smooth velocity ratio when the
correct family is available. It does not measure performance on new
galaxies. For each draw we fit a quadratic in radius to the logarithm
of the pressure-corrected speed ratio. The weights are the intrinsic
H I intensity times the product of the two speeds. We leave their
geometric mean at each emitting point unchanged and replace only
their ratio. Features common to both curves can thus survive.

We compare the full and smoothed profiles with equal weights for
the two gravity labels in each case. The statistic is the difference
between the two log predictive densities. We use the larger of the
two thresholds from smooth injections, at rank ceil[0.95 (n + 1)]
in each sorted calibration sample of size n. The test draws are
independent of these calibration draws within the original split.
A detection could reflect a smooth trend of higher order. This
experiment alone cannot identify the response to a particular gas
ring or yield a preference between gravity laws.

[Grammar 1796903](results/rar_p2_hcontrast_1796903/structure.csv)
reproduced the full likelihoods and matched both the support table
and the rates from 1796883 byte for byte. It also checked the smooth
QUMOND–NFW spectra against the earlier forward model. For each halo
we average the two detection rates with equal weight for the full
QUMOND and full halo injections. The false alarm rate uses equal
weights for the corresponding smoothed injections. We exclude all
other injection labels from these averages.

[Grammar 1796911](results/rar_p2_hpower_1796911/summary.csv)
recomputed those rates and resampled the calibration and test
splits 2000 times. Each replicate uses the same indices for all
halo choices, spectral weights and injection labels in one set.
The intervals cover the central 95% of these replicates, conditional
on fixed templates and on the pilot geometry. The dotted line marks
the nominal 5% false alarm probability.

![Spectral tests for each matched halo](results/rar_p2_hpower_1796911/comparison.png)

| Common mass selection | Halo in the pair | Detection (%) | False alarm (%) | Detection minus NFW (percentage points) |
|---|---|---:|---:|---:|
| m11q, m11i | NFW | 11.36 | 2.56 | — |
| | m11q | 7.10 | 2.56 | −4.26 [−7.95, +1.42] |
| | m11i | 4.26 | 2.56 | −7.10 [−13.07, −0.85] |
| m11i, m11e | NFW | 14.47 | 4.06 | — |
| | m11i | 6.35 | 3.05 | −8.12 [−13.20, −2.79] |
| | m11e | 11.17 | 4.06 | −3.30 [−10.41, +2.54] |

The table uses all three annuli and seven spectral weights per
annulus. The rates depend on the halo. For m11i both paired intervals
lie below zero. The two samples share the galaxy and can share draws.
They provide no independent replication. These are exploratory
intervals without a correction for comparisons across haloes. The
realized false alarm rates differ, so these are comparisons of the
same calibration rule rather than sensitivities at identical measured
false alarm rates.

The high odds for a halo in the first experiment coexist with weak
sensitivity to departures from the quadratic ratio in the second.
For this pilot we cannot attribute the odds to small-scale structure
in the rotation curve. For the galaxy sample, report the predictive
fit of each family, the comparison with a smooth ratio and the
dependence on the halo population separately. A self-consistent
hydrodynamic comparison still requires the simulated gas and stellar
distributions and velocities. No observed velocity field was unblinded.
