# Two acceleration matches in the same galaxy

A single ratio of accelerations at two radii mixes the mean radial slope
with the departure from a local RAR. We looked for a second pair that
shares neither radius. All four positions must pass the mass cuts with
the same gas scale and stellar mass-to-light ratios. We did not read
the SPARC columns for observed speed or speed error.

A [subsequent VLA-ANGST check and sample-history audit](ngc247_four_rings_2026-12-21.md) resolves the four NGC 247 rings. All three candidates at the 6 arcsec cut contributed observed velocities to a previous project analysis.

## Cancelling the radial slope

At radii (a,b) and (c,d) write D₁ and D₂ for the two outer minus inner
differences of log₁₀ acceleration. Write x = log₁₀(b/a) and y = log₁₀(d/c).
We compute

    C = (y D₁ − x D₂)/(x + y).

A common multiplicative speed calibration and any power law in radius
cancel in C. When the two baryonic accelerations match exactly within
each pair, every single-valued function of gbar gives C = 0. The two
pairs may have different absolute accelerations. We report approximate
and exact matches separately. Distinct radii do not imply statistically
independent measurements.

## The SPARC search

[Grammar 1797689](results/rar_fire_quartets_1797689/counts.csv)
independently recovered all 254 [single pairs](sparc_outer_coverage_2026-12-21.md).
For each pair the inner radius exceeds 7 kpc, the separation is at least
2 kpc and the two forces agree within 0.03 dex. Pairs may interleave.
The three common coefficients scale signed squared speeds for gas, disc
and bulge. The nominal vector is (1, 0.5, 0.7). The respective intervals
are [0.8, 1.2], [0.3, 0.7] and [0.5, 0.9]. A linear program tests whether
any positive pair of force ratios satisfies all constraints at once.
We check all eight corners to establish a guarantee throughout the box.
Each galaxy counts once in each row.

| Conditions | Some common mass vector | Nominal | Entire mass box |
|---|---:|---:|---:|
| All 175 | 23 | 15 | 3 |
| All radii ≤10.25 kpc | 5 | 2 | 0 |
| At the lower distance limit | 14 | 8 | 2 |
| Lower distance and 6 arcsec beam | 3 | 2 | 0 |
| Lower distance and 15 or 30 arcsec beam | 0 | 0 | 0 |
| Outside the previous 99, lower distance | 7 | 3 | 0 |

The distance test applies the original lower cuts at D minus its
catalogue error. For beam tests every consecutive gap in the sorted
quartet must span two circular FWHM along the projected minor axis
at inclination plus its error. The angular gaps themselves are fixed.
This is a planning cut. No single beam describes the SPARC compilation.
Prior exposure outside the 99-galaxy analysis is possible.

[Grammar 1797708](results/rar_fire_law_1797708/best.csv) shrinks all
three mass intervals about their nominal values by the same factor.
Each force inequality is affine, so its first zero along a ray to a
corner sets the limit. At the 6 arcsec cut NGC 247 tolerates 78.46%
of each half-width (7.53–9.69 and 8.62–10.76 kpc). NGC 1003 tolerates
only 3.40% (21.93–30.24 and 24.44–27.73 kpc). UGC 07524 requires a
change to the nominal mass model. Without an angular cut, UGC 00128
and UGC 09133 pass the entire box at the lower distance. Their widest
acceptable circular beams are 1.56 and 2.64 arcsec. Both participated
in the previous study.

The [map checks](results/rar_fire_law_1797708/beams.csv) use five
[header cards per image](results/sparc_four_beams/). Even if the beam
minor axis lies along the projected disc minor axis and the inclination
is at its lower limit, the largest deprojected beam spans at least
max(Bmaj, Bmin/cos i). The narrowest gap spans at most 0.17 such beams
in the [LVHIS natural-weighted image of NGC 247](https://www.narrabri.atnf.csiro.au/research/LVHIS/data/LVHIS-mom0/LVHIS007.na.mom0.fits)
and 1.59 in the [HALOGAS DR1 high-resolution map of NGC 1003](https://doi.org/10.5281/zenodo.3715549).
This research made use of data from WSRT HALOGAS-DR1. The header test
concerns these two integrated maps only. Warps, gas support, the beam
of each original velocity measurement and other surveys require separate
checks. We did not promote a galaxy to the independent sample.

## Imperfect matching in the simulated disc

Only m11b supplied a disjoint outer quartet among the four [FIRE hosts](fire_radial_support_2026-12-21.md).
For the original pairs 7.75–9.75 and 8.25–10.25 kpc, the 512³ field in
64 kpc gives C = −0.004969 dex for QUMOND, +0.000769 for the total
Newtonian field and −0.004226 for the empirical RAR. The residual
difference of QUMOND from the empirical law is −0.000743 dex.

For a sensitivity test let log₁₀ g be a function of log₁₀ gbar plus a
constant and a term linear in log₁₀ R. We bound the function's slope
between 0.5 and 1.0, or alternatively 0 and 1. Each of the three
intervals in ordered log₁₀ gbar has its own slope. A linear program
minimizes the largest absolute error across the four points.
[All three grids](results/rar_fire_law_1797708/law.csv) admit a fit to
QUMOND within numerical precision with the more restrictive bounds.
The total field has a minimum maximum error of 0.00314–0.00328 dex.
The extra radius term is essential to the interpretation. This flexible
fit cannot establish a universal local acceleration law.

For [ideal circular injections](results/rar_fire_law_1797708/precision.csv)
we also remove the intercept and radial slope by orthogonal projection
of all four log accelerations. If the projected model separation is d
dex and each log₁₀ speed has independent Gaussian error σ, the correct
binary choice has probability Φ(d/(4σ)) at equal prior weights. Hence
90% accuracy needs a per-ring standard deviation in ln V of at most
0.279% for QUMOND versus the total field and 0.034% for QUMOND versus
the empirical RAR on the 512³ grid. These are idealized requirements.
Beam mixing, uncertain geometry, uncertain masses and native gas motion
do not enter this calculation.

## Exact crossings on the three-dimensional mesh

[Grammar 1797724](results/rar_fire_double_1797724/contrasts.csv) repeated
the [disc and spherical control](fire_equal_acceleration_2026-12-21.md)
on three meshes. We fixed the two outer radii at 9.75 and 10.25 kpc
and independently located their Newtonian baryonic matches in the
7–9 kpc interval. At each trial radius we averaged the inward force
sampled on a circle. We searched for sign changes on a 0.01 kpc grid
and used Brent's method only when we found a single bracket.
[The scan](results/rar_fire_double_1797724/scan.csv) tests 256, 512
and 2,048 azimuths. It would miss unbracketed tangencies. The original
10.25 kpc crossings and QUMOND differences agree with 1797229 within
10⁻⁹ in kpc and dex respectively.

| Box, cells per side | Inner matches (kpc) | Disc D₁ (dex) | Disc D₂ (dex) | Disc C (dex) | Spherical C (dex) |
|---|---|---:|---:|---:|---:|
| 64 kpc, 512 | 8.4542, 8.2557 | 0.02016 | 0.03101 | −0.000170 | −0.000006 |
| 96 kpc, 384 | 8.3742, 8.1810 | 0.02127 | 0.03183 | −0.000122 | −0.000009 |
| 128 kpc, 512 | 8.3825, 8.1890 | 0.02098 | 0.03147 | −0.000124 | −0.000007 |

Values use 2,048 azimuths. The empirical C is consistent with zero
to 2 × 10⁻¹⁰ dex. Each QUMOND ratio is appreciable, yet one radial
slope accounts for almost all of their difference. The small disc
residual has the same sign on these meshes. Its magnitude varies
with the box, mesh and aperture. The inner matches are separated by
only 0.19–0.20 kpc, less than a cell on two meshes. The first pair
also falls short of 2 kpc on every mesh. These are numerical diagnostics.
They cannot establish a resolved local signal.

An exploratory check outside the original window fixes the outer
radii at 10.5 and 11.5 kpc. Both disc pairs span 2 kpc, but the inner
matches differ by only 0.00085–0.0171 kpc. The fine spherical control
has no sign-change bracket for 11.5 kpc. We exclude this extension
from interpretation. No projected velocity or spectrum was used
to move the roots.

To test the larger two-point differences we would need an independent
constraint on the smooth radial trend. A test of residual structure
also needs a resolved gap between every pair of adjacent measurement
radii. Passing the separation threshold within each match alone does
not suffice.
