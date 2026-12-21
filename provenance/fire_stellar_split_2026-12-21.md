# Do two stellar populations distinguish QUMOND from fitted haloes?

In these three simulated galaxies, resolving two stellar populations
adds little to the distinction. At least one of seven transferred haloes
matches the six QUMOND gas speeds and both stellar rms speeds to within
2 km/s in every one of the 18 combinations of view and gas beam. This
holds separately for metallicity and formation time. The tolerance is
illustrative. Neither the beams nor the repeated views constitute
independent galaxies.

![Maximum discrepancies after fitting one halo to gas and stars](results/rar_fire_splitscore_1799771/split.png)

[PDF](results/rar_fire_splitscore_1799771/split.pdf) ·
[Results by view](results/rar_fire_splitscore_1799771/best.csv) ·
[All 3,402 fits](results/rar_fire_splitscore_1799771/trials.csv) ·
[Grid comparisons](results/rar_fire_splitscore_1799771/report.csv)

Each point gives the lowest achievable maximum absolute discrepancy
in km/s. At left, the targets are circular speeds projected through the
gas beam and stellar virial estimates in the static QUMOND field. At
right, they are the actual motions of FIRE-2 gas and stars in the
original Newtonian simulation. The plot uses the narrowest available
gas beam for each galaxy. All fits keep the target baryons and use
one nonnegative mass multiplier for one alternative halo per view.

| Target and gas beam | Global QUMOND | By metallicity | By age | Native field by metallicity | Simulated motions by metallicity |
|---|---:|---:|---:|---:|---:|
| m11b, 1 kpc | 1.802 | 1.813 | 1.802 | 2.741 | 3.400 |
| m11b, 2 kpc | 1.548 | 1.579 | 1.548 | 2.706 | 3.388 |
| m11c, 2 kpc | 0.086 | 0.203 | 0.206 | 0.775 | 3.671 |
| m11h, 2 kpc | 0.558 | 0.719 | 0.651 | 0.207 | 3.563 |

All entries use the 512³ grid. For m11b they are medians over eight
angles. The first three columns of speeds use QUMOND targets. The
native field column uses the original Newtonian circular and virial
estimates while excluding the galaxy's own halo from the fit.
The changes in the QUMOND fits for the two population definitions
are at most 0.061 km/s under the grid and box tests. The marked
increase for simulated motions shows how much harder it is to
predict these velocities even in the gravity model that generated them.

## Forecasting stellar speeds from gas alone

After specifying the [population comparison](fire_stellar_split_plan_2026-12-21.md),
we added a check that selects the halo and amplitude by minimizing
the maximum discrepancy for the six gas rings alone. Each entry below
is the larger of the two stellar errors for the metal-poor and
metal-rich populations, in km/s. We show medians over azimuth for m11b.

| Target and beam | QUMOND prediction | Native field | Simulated motions |
|---|---:|---:|---:|
| m11b, 1 kpc | 2.877 | 3.788 | 4.743 |
| m11b, 2 kpc | 2.835 | 3.750 | 4.780 |
| m11c, 2 kpc | 0.751 | 2.425 | 6.922 |
| m11h, 2 kpc | 0.966 | 1.182 | 3.871 |

For every row the native field gives a larger stellar discrepancy
than QUMOND. Transferring a halo from another galaxy can produce this
error even with exact circular and virial targets. In m11c changing
from the 512³ reference to the wider 384³ box changes the selected
halo from m11v to m11h, moving the QUMOND forecast error from 0.751
to 0.299 km/s. The joint fit changes by only 0.025 km/s.
Gas alone can leave several very different halo shapes plausible.
A physical comparison needs independent constraints on halo structure
and its scatter at fixed baryonic properties.

[Grammar 1799779](tools/rar_fire_sforecast.py) ·
[Forecasts](results/rar_fire_sforecast_1799779/predictions.csv) ·
[Summary](results/rar_fire_sforecast_1799779/summary.csv)

## What a radial split measures

The two populations have distinct projected half-mass radii. The
metal-poor and metal-rich values in kpc are 1.70 and 1.10 in m11b,
2.47 and 1.58 in m11c and 3.25 and 2.79 in m11h. Using projected
radius directly yields a wider separation in radius. For m11b at
1 kpc the maximum residual in the joint QUMOND fit then rises from
1.802 to 2.450 km/s. That comparison uses gravitational moments,
which need an extra term before they can predict stellar velocities.

Let z and u denote centred position and speed along the sightline.
In a stationary tracer population with no surface flux, differentiation
of w z u gives

    <w u²> + <z u v_sky · grad(w)> = -<w z a_z>.

We divide by the mean weight. For the inner weight defined in the
[plan](fire_stellar_split_plan_2026-12-21.md), grad(w) equals
−2 ln(2) w R_sky / R_half², with R_sky a vector. The outer gradient
has the opposite sign. We verified cancellation in the sum. In m11c
including this term changes the inner kinetic estimate from 43.85 to
41.10 km/s. The native gravitational estimate is 40.56 km/s. The
2.74 km/s shift exceeds the entire 0.79 km/s difference in the joint
QUMOND fit for this view. A spectrum cannot measure the transverse
velocities needed for this correction. We therefore exclude the radial
split from the figure and from the population inference.

[Measured kinetic and gravity terms](results/rar_fire_splitscore_1799771/checks.csv)

## Reproduction and limits

- [Grammar 1799747](tools/rar_fire_stags.py) matched all
  [33,634](results/rar_fire_stags_1799747_0/progress.txt),
  [819,248](results/rar_fire_stags_1799747_1/progress.txt) and
  [722,807](results/rar_fire_stags_1799747_2/progress.txt) stars inside
  20 kpc to their archived positions and masses in order. The public
  FIRE-2 inputs use the prior ETags and sizes. Only the binary group
  assignments remain as additional particle data on Grammar.
- [Grammar 1799756](tools/rar_fire_splitlos.sbatch) used the
  [original solver](tools/rar_fire_losfields.py) and
  [population projections](tools/rar_fire_splitlos.py). Every summed
  pair recovers the original projected tensor. All eight full tensor
  tables match the previous files byte for byte. We use the common
  stellar centroid and systemic velocity. The rms includes rotation.
- [Grammar 1799771](tools/rar_fire_splitscore.py) used the
  [same bounded minimization](fire_losfields_2026-12-21.md) with two
  stellar rows. The error in the combined rms cannot exceed the larger
  of the pair errors by the reverse triangle inequality. The code
  checks this against the earlier optimum to 0.000002 km/s.

The tests use ideal mass weights, stellar labels and three-dimensional
membership. Finite boundaries, time evolution, luminosity weighting
and departures from circular or equilibrium motion limit the inference.
The static QUMOND field uses the baryons of a Newtonian simulation.
The alternative shapes span seven examples with adjustable amplitudes.
These fits cannot measure the prevalence of such matches in ΛCDM or
replace the paired hydrodynamic zooms. No observational velocities
were opened for this calculation.
