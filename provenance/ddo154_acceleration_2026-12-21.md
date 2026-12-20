# DDO 154 at matched baryonic accelerations

## Question and inputs

Does the [three-ring diagnostic](peak_ring_mesh_2026-12-21.md) resolve a
difference between QUMOND and a spherical NFW halo where the baryonic
acceleration is similar? We use the two [previously defined pairs](rar_zoom_equal_gbar.md#ddo-154-pressure-support-on-the-frozen-angular-pairs).
The centres are 150 and 240 arcsec for the first pair and 180 and 270
arcsec for the second. Each centre has neighbours 30 arcsec away.
The pairs share five of the seven rings. The selection used a tolerance
of 0.05 dex. We changed the statistic after studying this pilot galaxy.
An independent test requires other galaxies.

We use the [Iorio velocity table](results/ddo154_observed_1778230/README.md)
at its native angles. We convert angles to radii at 4.04 Mpc. The
[periodic reference calculations](results/ddo154_algebraic_1778186/README.md)
give the median radial acceleration on each ring for a fixed disc with
stellar mass-to-light ratio 0.5. QUMOND uses the full field solution.
The other prediction adds one of [18 spherical haloes](results/ddo154_photometric_halo_20261203/README.md)
to the same Newtonian baryon field. Each halo applies to all rings.
We check its enclosed mass against the archived 5.92 kpc value.
The two gas scale heights are 0.20 and 0.65 kpc. The 64 kpc box uses
250, 125 and 62.5 pc cells. The 128 kpc box provides a comparison
at 125 pc. These static calculations cannot establish AMR convergence
or predict how a live halo responds to a disc.

## Statistic and error model

We subtract the linear interpolation between the neighbours from
the acceleration at each centre. We then subtract the inner residual
from the outer residual. Uniform spacing makes this difference vanish
for any quadratic in physical radius. We use linear acceleration units
throughout. This changes both the scale and the weights relative to
the earlier comparison in log acceleration and log radius.

For the primary measurement we use the pressure-corrected circular
speed v and quoted error e. Let S be the velocity error covariance.
We consider independent errors and correlations exp(−|ΔR| / 1 kpc).
Both are assumptions. With Gaussian velocity errors, the estimate
(v² − e²) / R removes the mean noise contribution to acceleration.
For radii i and j the covariance of the two squared speeds is
4 vᵢ vⱼ Sᵢⱼ + 2 Sᵢⱼ², with the published speeds used in place of
unknown true speeds. Divide by Rᵢ Rⱼ and apply the same contrast
matrix to both covariance axes. Even independent velocity errors
give correlated contrasts. We repeat the comparison with uncorrected
rotation speeds, both with their quoted errors and with the circular
speed covariance held fixed.

D is the norm of the difference between the two model predictions
after whitening by the measurement covariance of the contrasts. The
same norm measures changes with numerical resolution. D is a forecast
of separation under an assumed error model. It has no calibrated
significance for these data. We do not fit the halo or marginalize
over distance, inclination, pressure, stellar populations or the
covariance between the mass map and the kinematics.

## What the paired radii measure

[Grammar 1797969](results/ddo154_acceleration_1797969/summary.json)
compares eight disc calculations with 18 halo assignments. The
outer minus inner baryonic offsets range from −0.0376 to −0.0306 dex
and from −0.0453 to −0.0395 dex. Neither pair satisfies 0.03 dex.

The [contrasts](results/ddo154_acceleration_1797969/contrasts.csv)
below use units of 10⁻¹² m s⁻². The errors assume independent
velocities. The model columns use 62.5 pc cells and the nominal SPARC
halo. Each prediction lists the 0.20 and 0.65 kpc cases in that order.

| Centres (arcsec) | Observed | QUMOND | Newtonian disc + NFW |
|---|---:|---:|---:|
| 150, 240 | +0.486 ± 2.385 | +0.629, +0.492 | +0.172, +0.144 |
| 180, 270 | −0.931 ± 2.211 | +0.537, +0.336 | +0.135, +0.104 |

Both models predict the opposite sign to the central estimate in the
second pair. Its measurement error exceeds twice its amplitude.
The off-diagonal covariance is −3.908 in squared table units. At
fixed covariance the pressure correction adds 0.049 and 0.063 to
the two measurements. The matched statistic gives smaller squared
residuals for NFW on the finest mesh, but the difference is small.

For either covariance choice the largest change in the paired model
difference from 125 to 62.5 pc is below 0.034 in D units. Doubling
the box at 125 pc changes it by less than 0.002. The change in QUMOND
alone need not shrink at each refinement. These are measured shifts
between grids. We have no bound on the continuum error.

## Local and broad radial variation

The [scores](results/ddo154_acceleration_1797969/scores.csv) give
these ranges of D at 62.5 pc over the two heights and 18 halo choices.
The first row uses seven rings. The last two use all twelve.

| Statistic | Independent velocity errors | 1 kpc correlation length |
|---|---:|---:|
| Two matched pairs | 0.280–0.551 | 0.351–0.689 |
| All ten three-ring residuals | 1.269–3.562 | 1.208–2.855 |
| After removing trends through cubic order | 0.649–0.954 | 0.735–1.098 |

Using all ten residuals removes only a constant and a linear trend.
For the last row, a second difference of the ten residuals also
removes quadratic and cubic terms in acceleration. This choice
tests sensitivity to smooth radial variation. It can remove real
galaxy structure as well. The three rows reuse the same data.

## What a single linear combination can distinguish

[Grammar 1797981](results/ddo154_discrimination_1797981/summary.json)
reproduced the two tables and summary from 1797969 byte for byte.
We projected the ten whitened residuals onto the two directions
generated by R² and R³. We checked that the squared norm of this
projection and the squared separation after removing cubic trends
sum to the original D² in every case. At 62.5 pc the two smooth
directions account for 58.0–94.9% of D² under independent errors
and 37.4–89.7% under correlated errors. The fraction depends on
the halo, disc thickness and error assumptions.

We next require one set of [radial weights](results/ddo154_discrimination_1797981/weights.csv)
to work across all the tabulated models. For each design and each
error model separately, choose a unit vector u in whitened coordinates
to maximize the minimum of u · (Q − N) over the predictions. Any
candidate u gives a lower bound. For any convex combination of the
difference vectors, its norm gives an upper bound by the Cauchy–Schwarz
inequality. The two bounds agree within 10⁻⁶. The optimization uses
the error covariance evaluated at the measured velocities. The
observed residual does not enter the objective.

In the shared case we pair the same baryon calculation in the two
models (144 differences). The independent case also permits the
two models to use different thicknesses and grids (1152 differences).
This last calculation is a sensitivity test. Both cases use the
same stellar mass-to-light ratio and the same input surface densities.

| Design | Shared, independent errors | Shared, correlated errors | Independent grids, independent errors | Independent grids, correlated errors |
|---|---:|---:|---:|---:|
| Matched pairs | 0.255 | 0.319 | 0.219 | 0.273 |
| All three-ring residuals | 1.241 | 1.088 | 1.223 | 1.073 |
| After removing cubic trends | 0.516 | 0.586 | 0.481 | 0.542 |

Each entry measures the largest guaranteed gap in units of the
assumed observational standard deviation. The guarantee covers only
the listed predictions and the indicated class of linear statistics.
The maximum over weights differs from the maximum over halo choices.

For this pilot the paired radii offer little leverage even after
optimizing their relative weights. Across all twelve rings the
guaranteed gap falls below 0.6 once we remove cubic trends. A finer
mesh alone is unlikely to resolve this observational limitation.
For a new galaxy, report broad curvature and localized structure
separately and specify the comparison before inspecting velocities.
An independent test still needs a new sample and a live cosmological
comparison.

## Reproduction on Grammar

Use the revision in each archive with the matching batch script
from the lagRamses checkout. The second job verifies the first
against the tables committed in its input revision. Each job used
one CPU, 1 GiB of requested memory and no snapshots.

```sh
sbatch provenance/tools/ddo154_acceleration.sbatch "$(cat provenance/results/ddo154_acceleration_1797969/revision.txt)"
sbatch provenance/tools/ddo154_discrimination.sbatch "$(cat provenance/results/ddo154_discrimination_1797981/revision.txt)"
```
