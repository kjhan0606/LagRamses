# Can multiple radii establish the sign of the acceleration change in m11b?

## From 232 pairs to one measurement

The [search](fire_host_pairs_2026-12-21.md) yielded 232 stable pairs
in a single FIRE-2 galaxy. Each has two radii above 7 kpc separated
by at least 2 kpc, matched to within 0.03 dex in baryonic acceleration
on three grids and after shifting both centres by ±0.25 kpc. We
[specified](fire_combined_plan_2026-12-21.md) the following test after
seeing the noiseless ordering. All comparisons are exploratory.

For fixed observed brightness, let Vᵢ be the ring speed from a linear
fit to the first moment and Hᵢ the fitted response to the speed law
√(R/9 kpc) in the inferred geometry. We form

    T = mean over usable pairs (V_outer / H_outer − V_inner / H_inner).

Each term has units of km/s. For exact recovery of circular speeds and
the ideal response, it measures a difference of square roots of radial
acceleration multiplied by √(9 kpc). A positive mean
need not imply an increase in every pair. In practice we estimate H
from the positive part of the measured brightness, convolved with the
beam. The [original calibration](fire_m11b_sign_2026-12-21.md) describes
the geometry and the noise model.

We sum the signed contributions of each ring to a single pixel map W.
For independent white noise convolved by a symmetric beam K with
pixel RMS σ after convolution, the conditional standard deviation is

    σ(T) = σ ‖K ∗ W‖₂ / ‖K‖₂.

The same pixels can enter both sides of T. The variance includes these
cross terms. We independently summed the ring fits in the first draw
of each view and noise setting to check the pixel calculation. The
variance conditions on the brightness map. We account for brightness
noise by averaging across 128 maps per view. We withhold a direction
and its opposite, calibrate each tail at 2.5% on the other six
directions, and repeat. All views use inclination 60°. The table
entries average conditional Gaussian probabilities across images
usable by all three methods. The files also give actual trial counts.

## Circular speeds from the midplane profile

[Grammar 1798669](results/rar_fire_m11bpool_1798669/summary.csv)
reproduced the single-pair rates and counts for all six existing controls.
At 1 kpc FWHM and peak S/N 100 we find the following detection rates
against constant acceleration normalized to 55 km/s at 9 kpc.

| Radii in kpc | QUMOND rise | Total decline | Native gas decline |
|---|---:|---:|---:|
| 9.625 and 11.75 | 6.29% | 36.66% | 53.15% |
| 7.75 and 10.25 | 11.05% | 91.76% | 86.48% |
| Combined | 12.88% | 83.66% | 82.74% |

The [median number of usable pairs](results/rar_fire_m11bpool_1798669/support_joint.csv)
is 232 in each setting. The minimum on common images is 163. The
QUMOND model produced 140 upward detections in 1024 draws at 1 kpc
and S/N 100 for the combined statistic. The constant control produced
29 rises and 31 declines. Varying its normalization to 70 km/s raises
the estimated false alarm probability for a rise to 4.15%. This
calibration depends on the signal amplitude.

Using the empirical RAR on the mean baryonic field for calibration
asks whether the contrast exceeds a local prediction. For the three
rows above the probabilities for QUMOND to exceed it are 7.27%,
18.69% and 17.31%. The combined statistic does not outperform both
individual pairs on this question. The earlier 12.47% quoted for
7.75 and 10.25 kpc used local gas positions in the force calculation.
The 11.05% above uses an azimuthally averaged midplane profile.

## Forces at the gas positions

[Grammar 1798688](results/rar_fire_m11bcellpool_1798688/summary.csv)
solved the periodic Newtonian and QUMOND equations on a 512³ mesh
in a 64 kpc box with 0.25 kpc smoothing. For each gas element we used
the inward radial component at its three-dimensional position to assign
a circular speed proxy √(R g). Here R is the cylindrical radius. The
[projection](tools/rar_fire_m11bcellpool.py) recovered 192 previous
velocity fits to within 10⁻⁷ km/s before changing the mask.

We require inward baryonic, total and QUMOND forces on common gas.
This excludes 133 elements with 0.0469% of the neutral mass. The maximum
fraction of the noiseless fit denominator lost in the [outer rings](results/rar_fire_m11bcellpool_1798688/loss.csv)
is 2.04 × 10⁻⁶ or less. We reconstructed the brightness, noise scale
and geometry for each draw with that mask.

Two additional controls multiply the inward baryonic acceleration
at each gas element by ν(y) = 1/2 + √(1/4 + 1/y). The vector control
uses the total magnitude of the Newtonian baryonic field divided by a₀
as y. The radial control uses its inward component divided by a₀.
Both use a₀ = 1.2 × 10⁻¹⁰ m s⁻². Neither control solves the second
Poisson equation. We use each one separately to calibrate the tails
and keep the QUMOND signal identical between tests.

![Detection rates with local gas positions](results/rar_fire_m11bcellpool_1798688/cells.png)

[PDF figure](results/rar_fire_m11bcellpool_1798688/cells.pdf) ·
[View-level rates](results/rar_fire_m11bcellpool_1798688/angles.csv) ·
[Coverage](results/rar_fire_m11bcellpool_1798688/support_joint.csv)

The table uses peak S/N 100. The first two columns of rates test each
model against constant acceleration. The other two give the chance of
a QUMOND injection exceeding the upper tail of each local prescription.

| Beam (kpc) | Radii (kpc) | QUMOND rise | Total decline | Above vector | Above radial |
|---|---|---:|---:|---:|---:|
| 1 | 7.75 and 10.25 | 12.55% | 91.67% | 12.72% | 18.46% |
| 1 | Combined | 11.43% | 84.05% | 10.35% | 16.72% |
| 2 | 7.75 and 10.25 | 7.52% | 92.36% | 11.47% | 16.95% |
| 2 | Combined | 7.06% | 76.05% | 8.23% | 12.40% |

At 1 kpc the native gas gave an 82.90% probability of a decline with
the combined statistic. We counted 118 upward detections in 1024
QUMOND trials and 862 downward detections for the total field.
The combined constant control gave 2.51% false rises, and the vector
control calibrated against itself gave 2.54%. At peak S/N 30 the
combined rise probability for QUMOND dropped to 3.70% and 3.06% for
1 and 2 kpc respectively, close to the 2.5% target false rise rate.

## Implications for selection

Pooling improves on the closest stable pair. Its small advantage
over the original pair for midplane QUMOND at 1 kpc disappears when
we sample the forces at the gas positions. These differences between
estimators have no demonstrated significance across galaxies. We
would keep the original pair as a reference and use the combined
measurement as a robustness check. An independent search should use
photometric coverage and projected sensitivity alongside baryonic
matching before opening measured velocities. An estimate of the
conditional sensitivity should include the spatial distribution of
the gas and the beam.

All results condition on one ΛCDM snapshot and its known mass model.
Only the native gas has evolved velocities. The injected speeds omit
pressure support and motions away from circular orbits. The test
measures the detectability of a sign under each hypothesis. It does
not measure the odds of one theory against another or establish a
discovery. The static periodic solver cannot validate AMR boundaries
or predict QUMOND galaxy formation.
