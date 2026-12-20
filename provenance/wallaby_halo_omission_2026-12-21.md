# How the halo library changes the inference from mock H I spectra

We used observed baryonic maps and synthetic kinematics throughout.
We did not use observed rotation velocities or spectra. The two
new maps are candidate satellites of different groups. We placed
unscaled spherical dark matter profiles from FIRE-2 in these maps.
This omits tides, stripping, host gravity, the QUMOND external field
and any response of these haloes to the replacement baryons. The
tests concern the inference procedure. They cannot establish which
gravity law describes these galaxies.

## Which maps support the same comparison?

[Grammar 1796931](results/rar_p2_firebank_1796931/pairs.csv) applied
the [pilot selection](wallaby_withheld_haloes_2026-12-21.md) to
the seven WALLABY fields. We tested all pairs among m11q, m11i,
m11e, m11h, m11d and m11b. The two stellar priors give 210 possible
field, pair and prior combinations. We require agreement within
0.3 dex of both stellar masses and emitting radii between 0.01
and 20 kpc. A donor with fewer than 40 possible draws in any split
cannot contribute a pair. For the remaining donors we check
positive squared streaming speeds and spectral coverage for both
the full and the smoothed predictions. A zero in an unevaluated
row does not count as a velocity failure. We require 40 usable
draws per split. Eight combinations qualified.

Only m11i and m11e under the constant SFR prior support a comparison
across three galaxies. J124433 is the original pilot. No second
central galaxy passed these cuts. The galaxy names below are abbreviated.

| Field | Group PGC | Status | Mass and radius | After velocity checks | Templates | Calibration | Test |
|---|---:|---|---:|---:|---:|---:|---:|
| J123636+063715 | 41220 | Satellite candidate | 1421 | 1208 | 626 | 297 | 285 |
| J124433−021916 | 42921 | Central | 766 | 766 | 378 | 191 | 197 |
| J124531−003203 | 42975 | Satellite candidate | 1745 | 682 | 352 | 157 | 173 |

[Grammar 1796948](results/rar_p2_firefit_1796948/summary.csv)
reproduced the pilot detection and false alarm rates for all 27
combinations of pair, fitted profile and spectral measurement.
The [transfer check](results/rar_p2_firefit_1796948/transfer.csv)
also reproduced the pilot results with the generating halo withheld.

## Can the spectra detect more than a smooth speed ratio?

For each pair of QUMOND and a chosen halo, compare its full predictions
with a quadratic fit to the logarithm of the pressure-corrected speed
ratio. Both alternatives preserve the geometric mean at every emission
point. The score is the log likelihood ratio for the full versus
smoothed contrast after marginalizing over gravity labels, rotation
sign and the library of nuisance draws. A high score need not indicate
a localized feature. A higher-order smooth radial trend could produce it.

The area under the ROC curve (AUC) measures how often a full injection
scores above a smooth injection from a distinct draw, with half credit
for ties and equal weight for each combination of gravity labels.
AUC = 0.5 is chance ordering. This statistic does not test QUMOND
against a halo directly. [Grammar 1796956](results/rar_p2_fireauc_1796956/intervals.csv)
checked the calculation with a sorted cumulative distribution and
resampled test indices 2000 times, pairing the methods and excluding
comparisons of the same original draw. Intervals are conditional on
the templates, geometry and assumed noise.

![Full versus smoothed contrast](results/rar_p2_fireauc_1796956/comparison.png)

| Field | NFW | m11i | m11e | m11i minus NFW, 95% bootstrap interval |
|---|---:|---:|---:|---:|
| J123636 | 0.583 | 0.551 | 0.591 | −0.032 [−0.041, −0.023] |
| J124433 | 0.700 | 0.578 | 0.612 | −0.122 [−0.138, −0.107] |
| J124531 | 0.796 | 0.544 | 0.646 | −0.252 [−0.280, −0.222] |

The decrease for m11i in the pilot appears in the two other fields.
The change for m11e in J123636 has the opposite sign and its interval
includes zero. The three fields share the same simulated haloes.
These intervals do not measure uncertainty across a population of
galaxies or account for the choice of comparisons.

## How often does a missing halo mimic QUMOND?

We used the full curves only. The data come from m11e, so any strong
preference for QUMOND over the candidate halo distribution is false
by construction. The criterion is a ratio of predictive densities
of at least ten. The two hypotheses have equal prior odds. Within
the halo distribution we give NFW half the weight, m11e a fraction
w and m11i the remaining 0.5 − w. NFW alone is a separate control.
These are assumed weights for a sensitivity test. They do not estimate
the abundance of these profiles in nature.

The first run stopped when a checksum command included an unused
JSON pattern. [Grammar 1796973](results/rar_p2_fireomit_1796973/verification.csv)
checked all 18 original omission rates. With m11e absent, 156 of
173 J124531 trials favoured QUMOND. Of these, 115 also passed its
separate absolute fit check. Omitting the first annulus gave 73 and
59, respectively. The first moments alone gave zero in both cases.

We then used 16 fresh noise and rotation sign realizations for each
test draw. The bars give the minimum and maximum across realizations.
The means below refer to all three annuli. Each realization reuses
the same nuisance draws. These are not 16 new galaxy samples.

![False preference for injected m11e](results/rar_p2_fireomit_1796973/comparison.png)

| Field | NFW alone | Omit m11e | w = 0.01 | w = 0.25 |
|---|---:|---:|---:|---:|
| J123636 | 8.0% | 11.1% | 7.1% | 1.8% |
| J124433 | 0% | 0% | 0% | 0% |
| J124531 | 91.5% | 88.8% | 33.9% | 3.8% |

For J124531, the [16 trials](results/rar_p2_fireomit_1796973/rates.csv)
span 85.5–92.5% when m11e is missing. The absolute QUMOND check
still accepts a strongly preferred but false model in 67.6% of all
m11e tests. Dropping the innermost annulus reduces the strong false
preference to 45.3%. Adding m11e at 25% reduces the false preference,
but also changes recovery of genuine QUMOND injections from 81.2% to
62.0% with all annuli.

We also tried calibrating the decision threshold on separate draws
from all three halo families, including m11e even when absent from
the likelihood. We took the largest of log(10) and each family’s
95th percentile at rank ceil[0.95 (n + 1)]. For J124531 with m11e
omitted, the resulting false preference falls to 4.15% but QUMOND
recovery falls to 2.89%. With m11e at 25% these figures are 3.25%
and 57.91%. This check deliberately uses knowledge of the omitted
family at calibration. A threshold calibrated only on familiar
profiles has no such guarantee on other haloes.

## Does the innermost emitting point select the result?

In the [pressure check](results/rar_p2_fireauc_1796956/pressure.csv)
we find the minimum over negative surface density slopes of
V_c / sqrt(−d ln Σ / d ln R). Above that dispersion the constant
dispersion model gives a negative squared streaming speed somewhere
on the grid. We repeated the selection independently and checked
every index against the spectral bank.

For J124531, all [682 draws](results/rar_p2_fireauc_1796956/cut.csv)
with a dispersion of 7 km/s survived. All 676 draws at 10 km/s and
387 at 13 km/s failed. The median limiting dispersion across the
1745 draws was 8.36 km/s. Among failed draws, the median limiting
radius was 26–28 pc, below the 40 pc dark matter softening of both
simulations. The invalid region accounts for a median 0.053% of
the intrinsic H I light. A selection determined by this unresolved
region is a substantial limitation.

We therefore used the [common velocity continuations](results/rar_p2_hicentre_1796964/counts.csv)
at 100 and 200 pc. Inside the specified radius the streaming speed
rises linearly from zero to the value at the first resolved grid
point outside the cut. The test first holds the 682 original draws
fixed. It then includes all 1745 draws while keeping the same rules
for separating the templates, calibration and test sets. The second
change affects the template library as well as the test population.

The initial wrapper imported an unrelated script entry point and
stopped on a missing support table. [Grammar 1796988](results/rar_p2_firecore_1796988/verification.csv)
used the same likelihood function as the archived central tests,
checked the raw indices, noise covariance and central selections,
and reproduced the original counts. The new calculation checks
sample likelihoods by direct summation over both rotation signs.

| Inner prescription | Test draws | False Q, omit m11e | False Q, w = 0.01 | False Q, w = 0.25 | Q recovery, w = 0.25 |
|---|---:|---:|---:|---:|---:|
| Original | 173 | 88.8% | 33.9% | 3.8% | 62.0% |
| 100 pc, original selection | 173 | 88.8% | 34.0% | 3.8% | 62.0% |
| 200 pc, original selection | 173 | 88.8% | 34.0% | 3.8% | 61.9% |
| 100 pc, expanded | 428 | 85.5% | 44.4% | 4.2% | 43.6% |
| 200 pc, expanded | 428 | 85.5% | 44.4% | 4.2% | 43.6% |

These [rates](results/rar_p2_firecore_1796988/rates.csv) average
over the same 16 realizations. With the 100 pc extension and the
expanded library, the omitted-halo rates are 88.3%, 84.8% and
81.3% at 7, 10 and 13 km/s. The false preference persists across
the assumed dispersions. The two central choices do not bracket
all plausible gas profiles.

## Consequence for the RAR analysis

An apparently decisive likelihood ratio can arise from a missing
halo even when the preferred QUMOND model passes a separate fit
check. Higher spectral sensitivity alone does not solve the problem.
The reverse control that includes the generating profile demonstrates
the effect of library membership. It is optimistic about the range
of haloes available to an observer. The 25% weight is not a proposed
physical prior.

For a future test on independent central galaxies, assess errors
on whole simulated galaxies excluded from the library. Include the
uncertainty in the halo population and the internal gas kinematics.
These hybrids reuse the same baryonic maps by construction. They
do not replace the planned matched cosmological hydrodynamic runs.
