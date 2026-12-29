# A radial difference can hide a substantial acceleration offset

[Figure (PDF)](comparison.pdf) · [Figure (PNG)](comparison.png) ·
[Forces](../iv_iso_1894930/profiles.csv) · [Contrasts](../iv_iso_1894930/summary.json)

The [first comparison across three boxes](../iv_box_1894916/README.md)
allowed the gas to redistribute. Grammar job 1894930 instead used one
frozen distribution of gas and stars in five periodic volumes. The gas
came from the [weak-field disc](../iv_equilibrium_1894890/weak/) in a
20 kpc box. We padded the domain with a uniform gas floor. The cell
width was 156.25 pc throughout. The results refer to the instantaneous
gravity sampled by the gas, with no time evolution.

## Interpretation of the figure

Panel a shows residuals relative to the empirical RAR in the 80 kpc
box. The two QUMOND solutions use a perpendicular Newtonian field of
0.003 and 0.03 a₀. In the Newtonian calculation we add the field of a
spherical NFW halo to the periodic baryonic field. All three models
use the same gas weights and the same baryonic reference at each ring.

The Newtonian model with the spherical halo gives 1.386 to 1.515 times
the inward radial acceleration in the strong-field QUMOND calculation.
The mean log ratio across seven rings is +0.16378 dex. It is +0.17080
dex in the three inner rings and +0.16045 dex in the three outer ones.
Their difference is only −0.01035 dex. An inner to outer contrast D
can cancel an offset that spans the whole disc. The full residual
profile and the common offset should accompany D in model comparisons.

Panel b compares just the halo component at 5.876 kpc. The periodic
calculation samples the tabulated spherical density on the mesh and
removes the mean in the Poisson solve. The spherical calculation
integrates each linear segment of the same density profile to get the
enclosed mass, then projects its gravitational field onto the radial
direction in the disc. The latter calculation changes only the halo
term. The baryon field remains periodic. The table ends at 17.33 kpc.
Boxes narrower than twice this radius also truncate the sampled halo.
The comparison includes mesh sampling, finite extent and periodic
images. It does not measure the effect of periodic copies alone.

Panel c shows D in the Newtonian models minus D in strong-field
QUMOND. D is the mean residual over 4.70–5.88 kpc minus the mean over
2.35–3.53 kpc. Each mean gives equal weight to its three rings.

| Box (kpc) | Periodic / spherical halo force at 5.88 kpc | Periodic halo minus strong (dex) | Spherical halo minus strong (dex) |
| ---: | ---: | ---: | ---: |
| 20 | 0.741 | −0.04718 | +0.01125 |
| 30 | 0.899 | −0.02585 | −0.00546 |
| 40 | 0.957 | −0.01697 | −0.00859 |
| 60 | 0.987 | −0.01240 | −0.01003 |
| 80 | 0.995 | −0.01132 | −0.01035 |

Both halo treatments give similar contrasts in the largest box. At
20 kpc even the sign depends on the treatment. A control with the
20 kpc periodic halo is inadequate for a quantitative comparison of
the two gravity models. This limitation does not introduce a halo into
the weak versus strong QUMOND experiment.

## Scope and checks

The calculation uses one prescribed halo, one gas distribution and
one field orientation. No observed velocity enters the comparison.
Neither the absolute offset nor its significance has been measured in
a population of live cosmological haloes. The vertical structure also
requires [a check with moving stars](../iv_balance_1894922/README.md).

The spherical mass integral reproduces the analytic result for a linear
test profile, including its outer cutoff. The QUMOND forces at 20 kpc
agree with the previous full-mesh reference across all seven rings.
Grammar job 1894937 recomputed D from the archived accelerations before
producing the figure and the [log ratios](level.json).
