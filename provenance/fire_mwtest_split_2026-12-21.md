# Why the projected gas differs from the circular prediction

The [original experiment](fire_mwtest_sky_2026-12-21.md) compared
the outer and middle parts of each rotation curve. Here we account
for the difference between the gas and the thin prediction that uses
the original halo. We use the original stellar mass in every case.

For each pair of profiles A and B define C(A,B) as the mean of
2 log₁₀(V_A/V_B) in the outer eight rings minus its mean in the
middle six rings. The fitted rotation speed is positive in every
ring. At fixed viewing geometry this contrast is additive, so

    C(gas, thin) = C(circular, thin) + C(gas, circular).

The intermediate circular control places gas particles on circular
orbits at their true cylindrical radii. It keeps the original sky
positions and heights. The first term measures the cost of assuming
a thin velocity field on the sky. The second measures the change
when the particles get back their original velocities. Each term
depends on the viewing direction and how we estimate the disc angles.

## Separate physical and measurement effects

We did not move particles or change the sky brightness map between
steps. The first correction uses the true angles for the model
velocity at each pixel centre, while the extraction ellipses stay
fixed. The next step evaluates the same thin velocity at the actual
projected position within each pixel. The third step uses the
particle's true radius and azimuth. This last difference includes
warps and offsets from a common plane as well as vertical thickness.

For a given ring let V be the fitted speed of the circular control
and Δ the total velocity increment contributed by the gas. The
brightness-weighted fit is linear in the projected velocity moments
when the light and geometry stay fixed. Write Δ = Δφ + ΔR + Δz.
For a component k we assign the following logarithmic change

    (2 / ln 10) × (Δk / V) × ln(1 + t) / t,   t = Δ / V.

We use the continuous limit at t = 0. This is the integral of the
logarithmic derivative when all increments increase together.
The azimuthal term measures departure from the native circular speed.
Radial and vertical motions are defined in the same global frame.
The assigned terms sum exactly, but correlated terms can cancel.
Their rms values cannot be added in quadrature.

## What dominates the radial difference?

At inclination 60° and a 1 kpc beam we evaluated eight azimuths per
galaxy. With angles inferred from the light, the rms contribution
from gas kinematics exceeds the difference between the two circular
models for m12i and m12f. The ordering reverses for m12m. The table
reports rms contrasts in dex across the eight azimuths. The last
column compares both circular injections using the same emitting gas
positions. The first column measures the orientation effect on the
prediction at fixed extraction ellipses.

| Galaxy | Orientation | Height | Azimuthal | Radial | Vertical | Combined gas motion | Model difference |
|---|---:|---:|---:|---:|---:|---:|---:|
| m12i | 0.0067 | 0.0117 | 0.0280 | 0.0300 | 0.0140 | 0.0491 | 0.0223 |
| m12f | 0.0320 | 0.0131 | 0.0254 | 0.0282 | 0.0107 | 0.0301 | 0.0197 |
| m12m | 0.0027 | 0.0092 | 0.0057 | 0.0100 | 0.0070 | 0.0102 | 0.0188 |

![Rms contributions by galaxy and angle estimate](results/rar_fire_mwsplitcompare_1800166/budget.png)

[Figure PDF](results/rar_fire_mwsplitcompare_1800166/budget.pdf).
Blue uses angles inferred from brightness. Orange uses the true angles.
Pixel sampling contributes less than 0.00002 dex rms in each galaxy
with inferred angles. Its bar is too short to see at this scale.

The direction matters. With inferred angles the absolute kinematic
contribution exceeded the model difference in six of eight views for
m12i, four for m12f and none for m12m. In m12f the orientation term
alone exceeded the thin model separation in five views. These
counts compare each sightline with its own reference, so they need
not follow the ordering of pooled rms values.

With true angles the combined geometric contribution across all
24 views fell from 0.0264 to 0.0094 dex rms. The kinematic term
changed from 0.0338 to 0.0324 dex, still above the 0.0186 dex rms
difference between circular models at known angles. These are
repeated projections of just three simulated discs.

## Can we subtract one velocity component?

We recomputed the two-interval comparison after setting each projected
velocity increment to zero, without changing the light or viewing
direction. For the azimuthal term this restores the circular speed.
Each entry counts views out of 24 in which the modified gas is closer
to the original halo prediction. We used angles inferred from light.
Both three-dimensional models know the true tracer positions.

| Motion used | Thin predictions | Three-dimensional predictions |
|---|---:|---:|
| Original gas | 11 | 14 |
| Restore circular azimuthal speed | 13 | 18 |
| Remove radial motion | 11 | 14 |
| Remove vertical motion | 10 | 14 |
| Keep only actual azimuthal motion | 10 | 16 |

Radial motion has a substantial rms effect. Its removal alone did
not increase the total number of views favouring the original model
in this test. Counts can hide opposing changes in individual views.
The result argues for modelling the velocity components together.
We cannot assume that restoring circular motion from a measured gas
field is possible without independent information about the potential.

[Component statistics](results/rar_fire_mwsplitcompare_1800166/budget.csv) ·
[Changes to gas motion](results/rar_fire_mwsplitcompare_1800166/changes.csv) ·
[Individual sightlines](results/rar_fire_mwsplitcompare_1800166/individual.csv)

## Reproduction

[Grammar array 1800123](tools/rar_fire_mwsplit.py) used the
[same angular grid and beams](fire_mwtest_split_plan_2026-12-21.md)
and compared all five recovered profiles with the previous measurements
to within 10⁻⁸ km/s. The three runs checked the velocity sum in each
ring to within 10⁻⁹ km/s. The following tables contain the fitted
velocity increments and two intermediate circular profiles.

[m12i](results/rar_fire_mwsplit_1800123_0/increments.csv) ·
[m12f](results/rar_fire_mwsplit_1800123_1/increments.csv) ·
[m12m](results/rar_fire_mwsplit_1800123_2/increments.csv)

[Job 1800166](tools/rar_fire_mwsplitcompare.py) verified that all
retrieved file ranges and their hashes matched the earlier data.
It recovered the [two combined terms](results/rar_fire_mwshape_1800130/reference.csv)
independently from the old profiles and checked the six-term sum
to 10⁻¹² dex. It also recomputed the allocation from the ratio of
the endpoint speeds. Adding the comparison labels to the summary left the
individual rows, model decisions and plotted image identical to job 1800137. Each entry is conditional on the chosen order
of geometric corrections and simultaneous changes in velocity.

The three galaxies evolved under ΛCDM. The QUMOND circular controls
do not model its gas dynamics. The simulations include no survey
noise in this test, and the different sightlines are correlated.
See the [velocity calibration test](fire_mwtest_calibration_2026-12-21.md)
for the separate effect of a common multiplicative error.
