# How mass estimates and angular resolution affect matched accelerations

For radii a < b, define D = log10[g(b)/g(a)] with g = V²/R. The
baryonic match requires |Dbar| ≤ 0.03 dex on every force grid. Test
selection separately from the signs of the two predicted contrasts.

## An independent FIRE-2 host

[Grammar 1797183](results/rar_p2_fireqgas_1797183/aperture.json) passed
the four-file mass check for m11q. The 20 kpc aperture contains 663610
star particles, 547414 gas elements and 6871398 dark matter particles.
[Grammar 1797205](results/rar_p2_fireqfield_1797205/summary.json)
applied the [fixed criteria](fire_m11q_kinematics_plan_2026-12-21.md).
All 20 radii passed the force and sampling checks, but no pair at
least 2 kpc apart passed the baryonic match. No azimuth passed the
regularity cut at either beam size. The smallest normalized residual
was 0.715, compared with a limit of 0.20. Thus m11q cannot test the
m11b sign reversal. We do not select a gravity model from its RMS errors.
The [m11b regression](results/rar_p2_fireqfield_1797200/summary.json)
reproduced all eight pairs, including three outer pairs.

## Mass sensitivity in m11b

[Grammar 1797224](results/rar_p2_firemassfit_1797224/robust.csv) varied
stellar mass by factors 0.6, 1 and 1.4 and gas mass by 0.8, 1 and 1.2.
The dark matter distribution and emission weights stayed fixed. We
solved QUMOND for each mass model. The three outer pairs have negative
D in the total Newtonian field and positive D in QUMOND for all nine
cases, three grids and 48 projection settings. These settings sample
one simulated galaxy. The [upper limits](results/rar_p2_firemassfit_1797224/limits.csv)
on the stellar to gas scaling ratio for a match are 1.726, 1.730 and
2.912 in the row order below. At 1.4/0.8 the first two pairs therefore
lose their match despite the opposite signs.

[Grammar 1797248](results/rar_p2_fireneutral_1797248/robust.csv) changed
the gravitational gas source while holding the emission fixed. Weighting
by the neutral hydrogen fraction reduces the gas mass from 8.015 to
5.088 × 10⁸ solar masses. This proxy assumes a constant hydrogen abundance
and makes no molecular correction. All three pairs pass both the match
and force checks in each of the seven prescriptions. All 144 comparisons
per pair and prescription give opposite signs. Entries below give median
D in dex across eight azimuths at 1 kpc beam width and 50 pc pixels on
the fine grid.

| Radii (kpc) | Total, full gas | QUMOND, full gas | QUMOND, neutral proxy | QUMOND, proxy at full mass | QUMOND, full profile at proxy mass |
|---|---:|---:|---:|---:|---:|
| 7.75, 9.75 | −0.07635 | 0.02063 | 0.02044 | 0.02480 | 0.01407 |
| 7.75, 10.25 | −0.09170 | 0.02916 | 0.02796 | 0.03309 | 0.02139 |
| 8.25, 10.25 | −0.07035 | 0.02806 | 0.02635 | 0.03030 | 0.02205 |

The gas profile and gas mass shift the predictions in opposite
directions here. The small net change for the proxy alone understates
both effects. These static comparisons do not include dynamical
readjustment of the gas or halo.

## WALLABY photometric feasibility

[Grammar 1797243](results/rar_p2_wallmatches_1797243/selection_check.csv)
checked 36 pairs in seven maps. Three pairs pass at least one choice of
prior and grid. Only WALLABY J124433−021916 at 1.5 and 2.5 beam radii
passes both stellar priors on both grids. No such pair spans two beams.
For this pair, 4095 of 4096 draws give at least 2 kpc separation but
only 876 place the inner radius beyond 7 kpc. This is a poor analogue
of the outer m11b pairs.

[Fine-grid predictions](results/rar_p2_wallmatches_1797243/predictions.csv)
give intrinsic QUMOND D of +0.0500 and +0.0798 dex for constant_sfr_broad
and broad_formed_mass, respectively. After projection with the measured
intensity weights the values are −0.0143 and +0.0112. The prescribed NFW
models give median projected D of −0.1331 and −0.1343. Grammar 1797235
had incorrectly required the measured intensity to have the same
monopole response as the symmetric model. The replacement checks that
response against 1796469 and enforces symmetry only for the nominal model.

[Grammar 1797268](results/rar_p2_wallpsf_1797268/predictions.csv)
isolated the beam and annular width using a fixed smooth light model,
pixels, mask and radius centres. At the native 30.13 arcsec beam and
one-beam annular width it reproduces the smooth predictions of −0.01295
and +0.01265 dex. Halving the width gives −0.00410 and +0.02313.
Reducing the beam to 80 per cent at the original annular width gives
+0.00366 and +0.03201. The first sign therefore depends on angular
resolution even at fixed annular width. This experiment cannot recover
unresolved structure. No observed velocity data enter the comparison.
We cannot infer a measured sign or favour either gravity model.
