# Native rotation curves and the RAR in three Milky Way mass galaxies

At the six fixed radii from 7.25 to 9.75 kpc, the simulated Newtonian
fields give higher circular speeds than static QUMOND in **all 18 rings**.
The mean differences are 3.39, 15.07 and 13.22 km/s. All four numerical
configurations give the same ordering at those radii. The fields use
identical stars and gas for each comparison. We did not rescale the
simulated halo or select it to match the rotation.

The local change of slope shows a different pattern. Both theories
give the same sign at each of the three selected radii. The largest
difference in the 1 kpc contrast is 0.0054 dex. Gas motion can obscure
such small differences even when it tracks the overall rotation well.

![Rotation speeds, relative accelerations and local changes of slope](results/rar_fire_mwcompare_1799891/curves.png)

[Curves in PDF](results/rar_fire_mwcompare_1799891/curves.pdf) ·
[All rings](results/rar_fire_mwcompare_1799891/curves.csv) ·
[Means, maxima and numerical checks](results/rar_fire_mwcompare_1799891/summary.csv)

## Differences in circular speed

The grey band covers the six rings. Columns follow the figure.
Acceleration differences are means of log₁₀(g_native/g_Q).
Speed differences are signed arithmetic means of V_native − V_Q.
The range includes the reference calculation and the three checks.

| Quantity | m12i | m12f | m12m |
|---|---:|---:|---:|
| Mean acceleration difference (dex) | 0.0124 | 0.0537 | 0.0406 |
| Mean speed difference (km/s) | 3.39 | 15.07 | 13.22 |
| Range of means (km/s) | 3.39–4.05 | 15.07–15.98 | 13.22–13.92 |
| Radius of largest absolute speed difference (kpc) | 15.75 | 7.25 | 5.75 |
| Signed difference there (km/s) | −9.42 | 15.20 | 14.37 |

The last two rows use the full 3.25–15.75 kpc search on the 512³ mesh.
In m12i the sign reverses towards larger radii. At 15.75 kpc a force
changes by 5.13% on widening the periodic box, so the maximum is
sensitive to the boundary. In m12f the largest force change over this
wider range also exceeds 5% (5.32%). The maximum change in the six
fixed rings across all runs is 2.12% or less. The numerical checks
bound sensitivity to these choices only.

## RAR residuals

![Acceleration relations and residuals for both groups of galaxies](results/rar_fire_mwrar_1799905/rar.png)

[RAR in PDF](results/rar_fire_mwrar_1799905/rar.pdf) ·
[Residuals](results/rar_fire_mwrar_1799905/rar.csv) ·
[Individual galaxies](results/rar_fire_mwrar_1799905/galaxies.csv) ·
[Variance decomposition](results/rar_fire_mwrar_1799905/budget.csv)

The dashed curve uses the empirical fit of [McGaugh, Lelli and Schombert
(2016)](https://arxiv.org/pdf/1609.05917), with the acceleration scale
fixed at 1.2 × 10⁻¹⁰ m s⁻². Each track covers six radii in one galaxy.
The green points in the rotation figure and the right panel here use
the mean streaming velocity of the simulated gas, weighted by mass
times neutral hydrogen abundance. The gas evolved under the native
Newtonian field. No observed spectra entered the calculation.

For a log acceleration difference d, compute the mean within each
galaxy, then the mean square about that value. Equal weights for
galaxies and rings give

    mean(d²) = mean(galaxy mean²) + mean[(d − galaxy mean)²].

The table reports the square roots of those terms in dex. The last
column gives the fraction of the mean square due to galaxy means,
including a systematic offset across the sample.

| Sample | Difference | Total | Galaxy means | Radial variation | Fraction |
|---|---|---:|---:|---:|---:|
| Eight m11 | Native − QUMOND | 0.1532 | 0.1522 | 0.0175 | 98.7% |
| Eight m11 | Gas − native | 0.3449 | 0.3415 | 0.0488 | 98.0% |
| Three m12 | Native − QUMOND | 0.0396 | 0.0395 | 0.0025 | 99.6% |
| Three m12 | Gas − native | 0.0149 | 0.0134 | 0.0065 | 81.0% |

The difference in shape over the narrow interval is smaller than
the gas discrepancy in both groups. Across 3.25–15.75 kpc the
contribution of galaxy means falls to 87.7% and 74.3% respectively
for native minus QUMOND. Those wider profiles include radii affected
by the box check. The groups also occupy different ranges of
baryonic acceleration at fixed physical radius. Their difference
cannot isolate a dependence on galaxy mass.

In the three m12 hosts the rms distances from the empirical fit are
0.0388 dex for the native field, 0.0038 dex for static QUMOND and
0.0462 dex for gas rotation. Agreement of the static prediction with
this reference tells us little about how the gas would have evolved
under QUMOND. The reference and the QUMOND interpolation function
also share the same acceleration scale.

## Location and sign of the strongest baryonic feature

The vertical dotted line in each column marks the radius selected
using only the baryon field on the fine grid. We subtract a straight
line in log acceleration versus log radius between R − 1 and R + 1 kpc.
All entries after the radius are in 0.001 dex.

| Galaxy | R (kpc) | Baryons | Native | QUMOND | Gas |
|---|---:|---:|---:|---:|---:|
| m12i | 6.25 | 11.81 | 8.07 | 8.80 | 12.84 |
| m12f | 9.75 | −18.43 | −10.39 | −15.80 | −10.24 |
| m12m | 3.75 | 16.92 | 12.59 | 13.77 | −0.37 |

In all three cases the strongest change of the same sign within
±1 kpc occurs at the selected ring for both force models on the
fine grid. In m12f the gas follows the native depression closely,
but using neighbours 2 kpc away changes its contrast to −39.25,
compared with −14.36 and −23.31 in the two models. In m12m the
gas nearly erases the feature. A single coincident radius provides
weak evidence for a gravity law. See [all feature measurements](results/rar_fire_mwcompare_1799891/features.csv)
and the [lower mass comparison](fire_mwtest_baseline_2026-12-21.md).

## Inputs, controls and limits

[Grammar 1799856](tools/rar_fire_mwpin.py) verified 16 parts of snapshot
600 in the public [FIRE-2 Core archive](https://users.flatironinstitute.org/~mgrudic/fire2_public_release/core/).
We used the three systems from the original public sample identified
by [Wetzel et al. (2023)](https://arxiv.org/pdf/2202.06969).
[Job 1799867](tools/rar_fire_mwfield.py) checked all headers, particle
counts and file versions, then read the central matter into memory.
The catalogue comparison uses the enclosed mass at the rounded R200m
and 90% of the stellar mass inside 20 kpc.

| Galaxy | High-resolution dark particles within 20 kpc | Within R200m | Nearest coarse particle (kpc) |
|---|---:|---:|---:|
| [m12i](results/rar_fire_mwfield_1799867_0/audit.json) | 3,445,090 | 29,443,753 | 542 |
| [m12f](results/rar_fire_mwfield_1799867_1/audit.json) | 4,412,476 | 42,221,529 | 1,110 |
| [m12m](results/rar_fire_mwfield_1799867_2/audit.json) | 4,673,863 | 38,007,548 | 671 |

The three 20 kpc source calculations used 512³ and 256³ in 64 kpc
and 384³ in 96 kpc. The last grid also used a 30 kpc source.
The solver uses 250 pc smoothing, periodic boundary conditions and
a second Poisson solve for the QUMOND excess. We kept the original
neutral gas plane in every run. We verified field addition separately
and used 256 azimuths. No snapshots or particle cutouts were saved.

The [sample and radius rules](fire_mwtest_plan_2026-12-21.md)
preceded the data extraction. [Grammar 1799891](tools/rar_fire_mwcompare.py)
applied them and reported the exploratory decomposition of each contrast.
The [RAR comparison](fire_mwtest_rar_plan_2026-12-21.md) is also exploratory.
[Grammar 1799905](tools/rar_fire_mwrar.py) reproduced the three lower
mass tables from 1799902 byte for byte before comparison with the new
sample. All five job groups completed successfully.

The galaxies are independent units for reporting, with repeated
measurements at neighbouring radii. The comparison uses simulated
ΛCDM galaxies and static fields. The paired lagRamses zoom simulations
must still reach galaxy formation to test the joint distribution
of baryonic acceleration, dark matter and gas kinematics.
