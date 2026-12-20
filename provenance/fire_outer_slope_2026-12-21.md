# What distinguishes the outer rotation curves in m11b?

The outer slope carries most of the information in these four rings.
At peak integrated intensity S/N 100, the classifier separates QUMOND
from the total FIRE-2 circular field with 97.7–98.3% balanced accuracy.
Once we allow a free power law in the recovered rotation speeds, the
same test reaches 57.4–58.7%. For QUMOND versus the empirical RAR the
corresponding figures are 71.2–72.7% and 51.2–52.1%. The comparison
uses one simulated galaxy and assumes its mass distribution is known.

[PDF figure](results/rar_fire_slope_1797338/split.pdf) ·
[Results by direction](results/rar_fire_slope_1797338/angles.csv) ·
[Analysis source](tools/rar_fire_slope.py)

![Recovery of circular controls with and without a free slope](results/rar_fire_slope_1797338/split.png)

## From a force difference to a speed difference

We use the [original outer pairs](fire_equal_acceleration_2026-12-21.md)
at 7.75–9.75, 7.75–10.25 and 8.25–10.25 kpc. For each pair we measure

    D = 2 log10(V_out / V_in) - log10(R_out / R_in).

A common velocity calibration cancels. [Grammar 1797323](results/rar_fire_localrar_1797323/intrinsic.csv)
compares four circular velocity laws for the same stars and gas. The first
uses the total Newtonian field of the FIRE-2 ΛCDM snapshot, including dark
matter. The second uses the full static QUMOND solution for the baryons.
The remaining two apply local laws to the mean inward Newtonian baryonic
acceleration g on each ring. We use g [1/2 + sqrt(1/4 + a0/g)] and
g / [1 - exp(-sqrt(g/a0))], with a0 = 1.2 × 10⁻¹⁰ m s⁻² throughout.

At 8.25 and 10.25 kpc the baryonic accelerations differ by −0.000101 dex.
The full QUMOND field gives D = +0.03106 dex. The local relations both
give about −0.000052 dex. The total FIRE-2 field gives −0.08016 dex.
QUMOND predicts 48.53 and 56.06 km/s. After matching the inner speed to
48.53 km/s, the outer QUMOND speed exceeds the empirical prediction by
1.97 km/s and the FIRE-2 prediction by 6.74 km/s. These are shape
differences. The unscaled FIRE-2 speed at 10.25 kpc is 61.27 km/s.

## Recovery and controls

We [replayed the earlier noise experiment](fire_observed_contrasts_2026-12-21.md)
using the original projected gas weights. The calculation injects each
circular profile at the cylindrical radius of each gas element. We
also project the native gas velocities separately. For each beam and
peak S/N we have eight azimuths at inclination 60° and 128 draws per
azimuth. We reuse the same noise for all models within a draw. Beam
convolution correlates neighbouring pixels. Each trial re-estimates
the inclination and position angle from the noisy brightness map.
All original ratios for the gas, total field, QUMOND and the two map
predictions agree to 10⁻¹⁰ dex, including identical missing entries.
For the last pair, projection reduces the median QUMOND minus empirical
difference from 0.03111 dex to [0.02806 and 0.02490 dex](results/rar_fire_classify_1797329/projection.csv)
at 1 and 2 kpc FWHM.

[Grammar 1797329](results/rar_fire_classify_1797329/scores.csv) first
compares squared distances from each trial to two predictions based on
the convolved image. A second estimator uses the full covariance of the
three D values. It estimates each class mean and the pooled within-class
covariance from simulated circular velocities at four azimuths. It then
classifies the other four using the linear discriminant with equal prior
weights, and exchanges training and test sets. Opposite views stay in
one set. The native gas never enters the calibration. Each beam and S/N
has its own fit. All scores require valid paired injections and map
predictions in all three contrasts. Balanced accuracy averages the two
correct classification rates. Chance gives 50%.

## Does local curvature distinguish the models?

[Grammar 1797338](results/rar_fire_slope_1797338/split.csv) decomposes
each vector D into a component parallel to log10(R_out/R_in) and two
orthogonal components. Multiplying the recovered speeds by C R^alpha
adds twice alpha times this direction. The two orthogonal components
therefore isolate departures from a power law across the four rings.
The script checks this invariance, reproduces every full classification
rate, then recalibrates the classifier in each subspace.

| Beam (kpc) | Peak S/N | Valid pairs of injections | Total vs Q, full | Total vs Q, slope removed | Empirical vs Q, full | Empirical vs Q, slope removed |
|---:|---:|---:|---:|---:|---:|---:|
| 1 | 10 | 898 | 56.6% | 50.4% | 52.3% | 50.1% |
| 1 | 30 | 1024 | 73.2% | 51.9% | 57.4% | 50.2% |
| 1 | 100 | 1024 | 97.7% | 57.4% | 71.2% | 51.2% |
| 2 | 10 | 776 | 57.3% | 50.3% | 52.0% | 50.1% |
| 2 | 30 | 1021 | 73.2% | 52.2% | 56.5% | 50.3% |
| 2 | 100 | 1024 | 98.3% | 58.7% | 72.7% | 52.1% |

At S/N 100 the slope alone gives 96.5–96.6% for the total field versus
QUMOND. After removing the slope, the median noiseless RMS difference
falls from 0.1060 to 0.0030 dex at 1 kpc and from 0.0954 to 0.0018 dex
at 2 kpc. With all contrasts the calibrated classifier puts the native
gas on the total-field side in about 96% of draws at S/N 100. That gas
evolved in the same ΛCDM potential. No public target velocity enters.

This is an exploratory test within m11b. The classifier has access to
simulations of both candidate signals and their noise. The two folds
share a galaxy, and the S/N levels share noise seeds. Neither the number
of draws nor the number of directions measures the size of an independent
sample. Removing a slope from recovered speeds also removes a possible
physical signal. It does not emulate fitting a halo before projection.
The next independent test should report the slope and the departures
separately, with mass and geometry uncertainties propagated through the beam.
The [mass uncertainties](fire_mass_uncertainty_2026-12-21.md) and
[external field](fire_environment_2026-12-21.md) remain separate checks.
Matched hydrodynamic evolution, including AGN feedback, remains open.
