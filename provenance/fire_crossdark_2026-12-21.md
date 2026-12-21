# Predicting stellar vertical motion when the target halo is unknown

Replacing the native dark force shape with the median of the other
seven haloes increases the median fractional prediction error from
12.9% to 21.1%. In three of the eight hosts a majority of the
windows pass the half-gap test for every donor. The result depends
on which halo shapes we allow, even when the same stars trace the
two components of the force.

![Hold out the target halo in each galaxy](results/rar_fire_crossscore_1799680/dark.png)

[Figure](results/rar_fire_crossscore_1799680/dark.pdf) ·
[Host summaries](results/rar_fire_crossscore_1799680/hosts.csv) ·
[All predictions](results/rar_fire_crossscore_1799680/predictions.csv) ·
[Controls](results/rar_fire_crossscore_1799680/sample.csv)

## What can be predicted using the other seven galaxies?

We followed the [design](fire_crossdark_plan_2026-12-21.md) using
the same snapshot as the [original comparison](fire_jointstars_2026-12-21.md).
Each donor supplies its own dark force after averaging around
its gas axis and reflecting about the plane. We integrate this force
over the target's stellar distribution at the original physical
radii. The ratio α of the donor's vertical to in-plane moments
therefore includes the target's tracer geometry. We used the median
of seven such ratios before scoring the vertical prediction

    predicted T_z = b_z + α (T_R − b_R).

Here b denotes the target's Newtonian baryon moments. T_R and T_z
are the stationary Jeans estimates. Predicting with T_R uses the
mixed velocity moment and therefore already requires three-dimensional
stellar motions. No target dark moment enters the prediction.
All 104 windows at a vertical half-width of 3 kpc had at least 100
effective stars. All in-plane dark moments and inferred amplitudes
were positive. These are overlapping windows in just eight galaxies.
We have previously examined these galaxies, so this is an internal test.

The left panel compares the absolute error relative to the native
vertical gravitational moment, used only to report the score. The
orange points use b_z + p_z from QUMOND, without matching T_R.
On the right we allow the halo in each window to match the QUMOND
in-plane force. The remaining model difference is p_z − α p_R.
We require the absolute stellar prediction error to fall below half
the magnitude of this difference. The two panels answer different
questions. In particular, QUMOND and the measured in-plane moment
can disagree. Asterisks identify MHD+.

| Galaxy | Median prediction error | Median absolute model difference | Pass using median α | Pass for every donor |
|---|---:|---:|---:|---:|
| m11b | 35.8% | 131.0% | 10/13 | 9/13 |
| m11c | 21.9% | 24.0% | 2/13 | 0/13 |
| m11d | 22.1% | 74.5% | 13/13 | 13/13 |
| m11e | 23.2% | 46.2% | 7/13 | 0/13 |
| m11h | 4.7% | 50.3% | 13/13 | 11/13 |
| m11i | 3.8% | 23.2% | 10/13 | 2/13 |
| m11q | 20.3% | 10.3% | 1/13 | 0/13 |
| m11v | 19.2% | 46.7% | 7/13 | 4/13 |

## Which uncertainties matter?

The median of host median errors is 13.9% using the symmetrized
native halo. With the other haloes the typical absolute change in
the prediction relative to using the actual halo is 13.0% of the
native vertical moment. The errors can cancel. We cannot add them
in quadrature. For 59 windows the stellar estimate lies outside the
range of predictions from all seven haloes. The range measures
sensitivity to this small set of donors and is not a confidence band.

The donor median is closer to the stellar estimate than unscaled
QUMOND in 90 windows. The half-gap count is 63. Only 39 pass for
every donor. In m11q the median halo prediction is closer in all
13 windows but only one passes the half-gap test. Matching radial
gravity almost removes the distinction for some halo geometries.
The stellar tracer evolved in the original Newtonian simulation.
These counts give no observational preference for that theory.

For positive donor in-plane moments, nonnegative mixtures have α
between the smallest and largest donor ratios. The half-gap margin

    |p_z − α p_R| − 2 |T_z − b_z − α (T_R − b_R)|

is piecewise linear. We evaluated the endpoints and the possible
zeros of both absolute-value arguments. Of the 104 windows, 39 pass
for all mixtures and 90 for at least one. In 17 windows the matched
model difference itself passes through zero. These statements allow
a different mixture in each window. They make no claim that one
equilibrium halo realizes all the extrema.

At half-widths of 2 and 4 kpc, 54 and 62 windows pass for the median
donor. Each width gives 39 passes across every donor, without requiring
the same windows to pass at all heights. Restricting the original
3 kpc test to the 103 previously eligible windows yields 63 passes
with the other haloes and 75 with the native shape. Using only Core
donors yields 57 of 104. A spherical halo with a flat circular speed
gives 82 of 104. The latter choice can overstate the separation.

## Numerical checks

[Grammar 1799658](tools/rar_fire_crossdark.py) reproduced the original
dark moments before averaging. Array indices follow the table order,
starting at zero. [Grammar 1799669](tools/rar_fire_crossscore.py)
scored the seven separate donors. Job 1799672 added the continuous
test. Job 1799680 separated adjacent tick labels. All four tables
in the final two jobs agree byte for byte. The largest prediction
changes at 3 kpc, divided by native vertical gravity, were 0.021%
for 64 instead of 128 azimuths and 0.009% for twice the table spacing.
Using the coarser 64 kpc box or the wider 96 kpc box changed the
predictions by at most 0.29% or 1.04% relative to the fine grid.
None changed the half-gap classification. The wider box changed one
direct nearest-model comparison. See the [numerical checks](results/rar_fire_crossscore_1799680/accuracy.csv).
