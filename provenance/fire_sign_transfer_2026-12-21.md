# How often does a constant acceleration look like a change in another galaxy?

The calibration from m11b missed its 5% target in the six other FIRE-2
hosts. At peak S/N 100 the mean probability of reporting a change in
either direction reached 9.56% with a 1 kpc beam and 8.32% with a
2 kpc beam. The largest error came from m11d. In that galaxy, at 1 kpc,
a constant acceleration looked like a rise 18.16% of the time and a
decline 7.08% of the time. None of the eight views of m11d passed
the earlier test of regular rotation.

## Transfer to different gas distributions

All rows in the table use the 55 km/s null and S/N 100. The first
two rates use all accepted photometric fits. The last two compare
orientations on the same subset of images at 1 kpc. Each host has
at most 1,024 images per beam. The [rates](results/rar_fire_signrates_1798569/rates.csv)
are conditional probabilities averaged over those images.

| Host | 1 kpc | 2 kpc | Shared images at 1 kpc | Fitted angles | True angles |
|---|---:|---:|---:|---:|---:|
| m11b, calibration | 5.00% | 5.00% | 1024 | 5.00% | 4.94% |
| m11d | 25.24% | 22.82% | 900 | 23.41% | 8.02% |
| m11e | 5.68% | 4.88% | 1020 | 5.68% | 5.65% |
| m11h | 8.15% | 6.30% | 446 | 8.15% | 5.28% |
| m11q | 4.28% | 4.15% | 651 | 4.40% | 5.62% |
| m11c, MHD+ | 5.43% | 5.29% | 614 | 5.32% | 5.14% |
| m11v, MHD+ | 8.59% | 6.49% | 1024 | 8.59% | 5.44% |

![False alarm rates at the fitted and true orientations](results/rar_fire_signrates_1798569/transfer.png)

[Figure PDF](results/rar_fire_signrates_1798569/transfer.pdf) ·
[Per direction](results/rar_fire_signrates_1798569/views.csv) ·
[Equal host averages](results/rar_fire_signrates_1798569/summary.csv)

The dotted line marks 5%. Both panels use only images accepted in
both reductions. Among the six other hosts, the mean fell from 9.26%
to 5.86% for a 1 kpc beam and from 7.71% to 5.71% for a 2 kpc beam
with the true angles. At S/N 30 the four rates were all between
4.43% and 4.71%. At higher S/N a smaller statistical error can expose
the effects of a systematic error in the fitted geometry.

At 1 kpc the four other Core hosts averaged 10.84% at S/N 100 with
all accepted image fits. The two MHD+ hosts averaged 7.01%. These small
samples differ in their galaxies as well as in their physics. The six-host
rate changed from 5.76% to 13.82% on changing the null amplitude from
40 to 70 km/s. The additional variance estimate below gave 9.82% at
55 km/s using actual draws. Propagating flux errors alone did not
establish reliable coverage.

## Implications for a test of gravity

[Intrinsic midplane profiles](results/rar_fire_signrates_1798569/intrinsic.csv)
give a rise in QUMOND and a decline with dark matter in m11b. In all
six other galaxies both accelerations decline across the same pair.
The baryonic acceleration decreases by 20.8–36.6% there. These radii
therefore test the measurement procedure outside m11b but supply no
new examples at equal baryonic acceleration. The choice of a suitable
radial pair must come from each galaxy's baryonic map. A second
requirement is a calibration that includes the uncertainty in that
galaxy's orientation and rotation amplitude.

## Which angle matters in m11d?

We chose m11d for a follow-up after seeing its high error rate.
The median absolute errors at 1 kpc and S/N 100 were 10.52° in
inclination and 17.55° in position angle. [Grammar 1798573](results/rar_m11d_orientation_1798573/orientation.csv)
used the same noise and fixed one angle at a time. The [analysis](tools/rar_m11d_orientation.py)
first reproduced both earlier reductions to numerical precision.
The table uses only trials that passed all four reductions. The smaller
common set explains the difference from the first table.

| Beam | Shared images | Both fitted | True inclination | True position angle | Both true |
|---|---:|---:|---:|---:|---:|
| 1 kpc | 788 | 23.32% | 16.37% | 8.84% | 8.63% |
| 2 kpc | 865 | 19.08% | 14.52% | 6.98% | 7.18% |

Fixing the position angle gave the larger reduction at both resolutions.
At 1 kpc almost all false detections in this common subset were rises
when we fitted both angles. An independent estimate of the projected
major axis would help in this host. Even with the true orientation
the error exceeds the intended 5%. This test supplies no universal
tolerance on position angle or evidence for a new force law.

## Design and limits

We used the [fixed plan](fire_sign_transfer_plan_2026-12-21.md) and
the [same measurement](fire_m11b_sign_2026-12-21.md) at 7.75 and
10.25 kpc. We knew the force profiles and gas kinematics of all these
hosts. Only m11b supplied the calibration. The six other systems test
whether the thresholds transfer across gas distributions. No new
observational velocities entered. The [outer ring in m11i](results/rar_p2_firepopulation_1797459/radii.csv)
has an effective count of 84.6 and fails the cut at 100.

For each galaxy we observe the simulated neutral gas mass proxy in
eight directions at an inclination of 60°. We inject circular motion
with V = 55 √(R / 9 kpc) km/s. Its radial acceleration is constant.
We repeat the injection at 40 and 70 km/s at 9 kpc. Other trials
use midplane circular speeds from the total Newtonian and baryonic
QUMOND fields. The native velocities come from the published FIRE-2
trajectory in ΛCDM. The simulated circular controls impose radial
balance. They omit pressure and radial motion.

The fitted velocity in a ring is N/D, with N the first moment weighted
by f = sin(i) cos(θ) and D the integrated intensity weighted by f².
Let h be the response of a thin disc with unit null speed at 9 kpc,
inferred from the blurred brightness. Each trial fits the orientation
within 15 kpc. We also repeat the entire measurement at the true
orientation on the same noisy image. Natural thickness and substructure
still affect this second fit. The primary score divides the difference
T = V₂ − (h₂/h₁)V₁ by its standard deviation under first moment noise.
Each beam and peak S/N uses the [two quantiles](results/rar_fire_signrates_1798569/thresholds.csv)
from all eight m11b directions. Its calibration rate is 5% by design.

For each accepted brightness image we integrate over the Gaussian
noise of the first moment. We average the probabilities within a host
and then weight the hosts equally. Entries with zero accepted images
contribute no estimate. We track both independent masks and their
intersection. Repeated views and trials measure sensitivity within the
same system. They cannot supply a population confidence interval.
The regularity flags refer to noiseless, correctly oriented maps
from the [earlier projection](fire_projected_rotation_2026-12-21.md).
We apply no velocity cut to the injection test. Irregular hosts probe
the measurement under adverse conditions. They supply no independent
sample of regular rotating discs.

### Additional check with uncertain intensity

Let g = (−h₂/(h₁ D₁), 1/D₂).
The conditional variance uses the quadratic form of g with the
covariance of N. For a first-order check we fit A = (h · V)/(h · h).
We add the quadratic form of A g h with the covariance of D, where
the product is component by component. We propagate the beam in both
covariances through the adjoint weights. The integrated flux and first
moment errors are independent under the symmetric channel convention.
This derivative holds the fitted orientation and h fixed. It omits
their responses to noise. We compare the resulting score to ±1.96
using actual draws because the estimated A depends on the measured
velocity. This diagnostic uses no thresholds from m11b.

## Checks

[Grammar 1798550](tools/rar_fire_signtransfer.sbatch) verified the
stored profiles at six radii in every view, including the earlier
receding-side convention for the gas. For m11b it also recovered the
original gas, two circular and null scores and missing entries to an
absolute tolerance of 10⁻⁸. The first array 1798533 stopped when
saving the fitted orientation. We corrected the array dimensions to
record one inclination and one position angle per image. The successful
jobs used revision d690814c. See the [projection code](tools/rar_fire_signtransfer.py)
and the [m11b](results/rar_fire_signtransfer_1798550_0/) and
[m11d](results/rar_fire_signtransfer_1798550_2/) records.
[Grammar 1798569](tools/rar_fire_signrates.py) checked all support counts
and the original m11b calibration probabilities. The tabulated rates
in rates.csv are fractions. The rates in summary.csv are percentages.
All calculations used existing snapshots. The trial arrays remain on
GPFS with their checksums. Only compact tables and diagnostics enter Git.
