# A common velocity scale cannot match the whole disc

[Grammar job 1800012](tools/rar_fire_mwproject.py) measured how an
error in distance or inclination would change the inferred acceleration
in [three simulated galaxies](fire_mwtest_2026-12-21.md). The test uses
the full three-dimensional field solutions from job 1799867.
[The analysis plan](fire_mwtest_mass_plan_2026-12-21.md) separates this
geometric effect from a change in the stellar mass.

## An amplitude match

Let d be the mean of log₁₀(g_target/g_Q) over the six rings at
7.25–9.75 kpc. At fixed angular radius and line-of-sight velocity,
the inferred acceleration varies as 1/(D sin² i). A distance change
alone requires D_fit/D_true = 10ᵈ. A change in inclination alone
requires sin i_fit = sin i_true × 10^(d/2). These are alternatives.
The distance scaling assumes a homologous mass distribution with
fixed surface density. The inclination scaling neglects changes in
deprojection, ring assignments and the inferred surface density.

| Galaxy | Distance shift | Inclination shift from 60° | Distance shift using gas motion | Inclination shift from 60° using gas |
|---|---:|---:|---:|---:|
| m12i | +2.90% | +1.46° | +3.62% | +1.83° |
| m12f | +13.15% | +7.10° | +18.62% | +10.60° |
| m12m | +9.79% | +5.15° | +7.17% | +3.71° |

The first two columns use the circular speed in the original simulation.
The other two use the azimuthal speed weighted by neutral gas mass.
A 75° inclination leaves too little freedom to reach the circular
speed target for m12f or m12m. The [table of shifts](results/rar_fire_mwproject_1800012/projection.csv)
leaves such entries blank. These are required changes, not measured
errors or priors for observations.

## Testing other radii without another fit

Subtracting d cancels any constant error in the acceleration scale.
The resulting outer mean compares the shape of the two rotation curves
between 7.25–9.75 and 10.25–13.75 kpc. All entries below are in dex.
A negative entry means the target has less acceleration relative
to QUMOND in the outer region than in the fitted region.

| Galaxy | Circular speed target | Range over four numerical choices | Gas motion target |
|---|---:|---:|---:|
| m12i | −0.0217 | −0.0217 to −0.0192 | −0.0443 |
| m12f | −0.0168 | −0.0168 to −0.0135 | +0.0136 |
| m12m | −0.0183 | −0.0183 to −0.0161 | −0.0173 |

The sign for the gravitational field agrees across the four calculations
in each galaxy. Gas motion reverses the sign in m12f. There the rms
difference between gas and circular accelerations reaches 0.0530 dex
in the outer region. A single adjustment to the velocity scale would
miss this effect. See the [residuals at all three radial intervals](results/rar_fire_mwproject_1800012/spatial.csv).

The test uses three known ΛCDM galaxies at one epoch. The radial
intervals were chosen after seeing their original curves. Numerical
variants probe mesh size, box size and source cut, with no extra
independent galaxies. These results motivate testing the radial
contrast against stellar mass and gas kinematics. They cannot
establish a preference for a gravity law.
