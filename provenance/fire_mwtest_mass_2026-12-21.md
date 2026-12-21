# How much can the inferred stellar mass change the acceleration test?

We asked two different questions. How far must we shift the stellar
mass in QUMOND to reproduce the original acceleration of the simulated
galaxy? How much do the theories differ if we change the stellar mass
in both calculations? We kept the stellar positions and gas fixed
throughout. The original dark matter distribution enters only the
Newtonian calculation.

## Fitting a fixed target

For each simulated galaxy we matched the mean logarithmic acceleration
over the same six radii from 7.25 to 9.75 kpc. The first target uses
the circular speed in the original simulation. The second uses the
mean azimuthal velocity weighted by the neutral gas mass proxy. In each
case the target stays fixed when we vary the stellar mass. At fixed
light, a common fractional change to all stellar masses corresponds
to the same change in the stellar mass-to-light ratio.

| Galaxy | Increase for circular speed | Range over grids | Increase for gas rotation | Range over grids |
|---|---:|---:|---:|---:|
| m12i | 4.25% | 4.25–4.72% | 5.31% | 4.45–5.38% |
| m12f | 18.04% | 18.04–19.05% | 25.65% | 25.45–25.70% |
| m12m | 13.28% | 13.28–13.42% | 9.72% | 8.75–9.81% |

All 18 matches lie inside the scan. The repeated solutions have a
maximum absolute mean discrepancy below 0.000004 dex. The primary
values use 512³ cells. Varying the resolution alone from 512³ to 256³
changes the inferred increases for circular speed by less than 0.02
percentage points. Extending the source region and increasing the
box size has a larger effect.

## Does the match extend to other radii?

For each fit we used the same mass at 3.25–6.75 and 10.25–13.75 kpc.
The entries below are means of log₁₀(g_target/g_Q) in dex. Each
target uses its own mass fit. A negative value means QUMOND gives
the larger acceleration on average.

| Galaxy | Inner, circular | Outer, circular | Inner, gas | Outer, gas |
|---|---:|---:|---:|---:|
| m12i | +0.0082 | −0.0198 | +0.0115 | −0.0419 |
| m12f | −0.0124 | −0.0097 | −0.0371 | +0.0232 |
| m12m | −0.0043 | −0.0134 | −0.0195 | −0.0136 |

Each outer sign persists on all three grids. In m12f the change
from circular motion to gas rotation reverses the sign. This also
happened in the [geometric test](fire_mwtest_projection_2026-12-21.md).
The three simulated galaxies do not establish a universal sign.

The rms logarithmic discrepancies for the circular target change
as follows. The mean agrees in the fitting interval by construction.
The remaining rms there measures radial variation.

| Galaxy | Inner, before → after | Fit, before → after | Outer, before → after |
|---|---:|---:|---:|
| m12i | 0.0227 → 0.0084 | 0.0129 → 0.0031 | 0.0123 → 0.0212 |
| m12f | 0.0468 → 0.0147 | 0.0537 → 0.0010 | 0.0381 → 0.0118 |
| m12m | 0.0409 → 0.0073 | 0.0406 → 0.0015 | 0.0233 → 0.0145 |

## Using the same stars in both fields

For a stellar mass factor f, the acceleration of the Newtonian
model becomes g_original + (f − 1) g_stars. We recomputed QUMOND
for this same stellar mass. The comparison now tests the difference
of the two fields at a common input, with an unchanged dark halo.

![Mean acceleration differences as stellar mass varies](results/rar_fire_mwmasscompare_1800087/stellar.png)

[Figure PDF](results/rar_fire_mwmasscompare_1800087/stellar.pdf).
Blue and orange compare QUMOND with the original circular acceleration
and gas rotation. Green changes stellar mass in both models. Points
show the 512³ values and shading spans all three numerical choices.

At f = 1.4 the original circular targets fall below QUMOND by
0.0906, 0.0564 and 0.0707 dex in the fitted interval. When both models
use f = 1.4, the differences become −0.0007, +0.0324 and +0.0253 dex.
For m12i the sign at this factor changes with box and source size.
For m12f and m12m the Newtonian field with the original halo gives
higher mean acceleration at every sampled common mass. This test
does not set the mass-to-light ratio of NGC 2403 or any other
observed galaxy.

## Checks and interpretation

The [analysis plan](fire_mwtest_mass_plan_2026-12-21.md) refers to the
[three FIRE-2 galaxies](fire_mwtest_2026-12-21.md). Grammar array
1800000 read the pinned star and gas positions and masses. It reproduced
the archived Newtonian baryonic and QUMOND radial forces at the original
mass on each grid. The tests used 256³ and 512³ cells over 64 kpc
with sources inside 20 kpc, and 384³ cells over 96 kpc with sources
inside 30 kpc. The latter test changes the box and source cut together.
The smoothing width was 250 pc throughout.

We combined the separately computed Newtonian potentials of stars and
gas at eight mass factors from 0.8 to 1.5. At every factor the
[solver](tools/rar_fire_mwmass.py) recomputed the three-dimensional
QUMOND source and solved the second Poisson equation. We inverted
the monotone sequence by cubic Hermite interpolation and repeated the
field calculation at each inferred mass. The interpolation error is
distinct from changes with grid spacing or box size.

The first summary job 1800028 stopped because it compared target minus
prediction against a log of prediction minus target. We corrected the
sign in the comparison and tightened the tolerance to 5 × 10⁻¹⁴ dex
with zero relative tolerance. The field results have not changed.
[Job 1800087](tools/rar_fire_mwmasscompare.py) independently checked
the mass scaling of the Newtonian fields and recovered the signed
logarithmic differences from the radial tables. Each result below
contains a scan and two fitted profiles for each numerical setup.

[m12i](results/rar_fire_mwmass_1800000_0/profiles.csv) ·
[m12f](results/rar_fire_mwmass_1800000_1/profiles.csv) ·
[m12m](results/rar_fire_mwmass_1800000_2/profiles.csv) ·
[All mass trials](results/rar_fire_mwmasscompare_1800087/common.csv) ·
[Summary by region](results/rar_fire_mwmasscompare_1800087/summary.csv) ·
[Radial profiles](results/rar_fire_mwmasscompare_1800087/radial.csv)

These shifts do not estimate stellar population parameters. The gas
and halo do not respond dynamically to a change of stellar mass.
None of the galaxies evolved under QUMOND. The test measures
sensitivity in three known galaxies, with no independent validation
or comparison of cosmological abundances.
