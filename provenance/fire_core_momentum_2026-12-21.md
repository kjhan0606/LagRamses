# Can gas motions recover the radial force in five more FIRE-2 galaxies?

We applied the [comparison plan](fire_core_momentum_plan_2026-12-21.md)
to all five remaining Core galaxies. The [m11h pilot](fire_m11h_momentum_2026-12-21.md)
motivated the experiment. We had already examined the final rotation
curves of all six systems. The plan fixed the time test before we
measured earlier momenta in the other five. Each galaxy counts once.

## Test in three dimensions

We used snapshots 598–600 of [FIRE-2 Core](https://users.flatironinstitute.org/~mgrudic/fire2_public_release/core/).
We followed the snapshot conventions of [Wetzel et al.](https://arxiv.org/abs/2202.06969)
for masses, positions, velocities and specific internal energy. The
public time tables give the intervals ending at snapshot 600.

| Runs | Short interval (Myr) | Wide interval (Myr) |
|---|---:|---:|
| m11b, m11q | 2.218 | 4.437 |
| m11d, m11e, m11i, m11h | 2.289 | 4.581 |

We follow the final centre backwards at its measured peculiar velocity
and keep the same axes. The disc normal follows the angular momentum of
the neutral gas proxy within 10 kpc at the final epoch. The test uses
all gas, including gas off the plane. We use the [same compact windows
and radial momentum equation](fire_m11h_momentum_2026-12-21.md#radial-momentum-of-the-gas).
The six window centres run from 7.25 to 9.75 kpc in steps of 0.5 kpc.
The primary half-widths are 1.5 kpc in radius and 6 kpc in height.
All windows lie entirely within the 20 kpc aperture.

The direct gravitational terms L and Q are mass-weighted means of
−R g_R at the gas positions, including any outward forces with their
signs. For L we solve Poisson's equation for gas, stars and dark
matter. For Q we solve the [static QUMOND equation](fire_native_kinematics_2026-12-21.md#force-calculation)
for gas and stars. Both use a 512³ mesh in a 64 kpc periodic cube
and 0.25 kpc Gaussian smoothing. Both fields exclude external
sources. We also evaluate the Newtonian field of the same baryons.
The code checks the midplane profiles against the earlier 160 radii
before evaluating the gas-weighted fields. We keep the native gas
kinematics separate from these direct forces.

The gas yields four estimates E in (km/s)².

1. Square the mass-weighted mean azimuthal velocity.
2. Add the thermal pressure term, taking p/ρ = 2u/3.
3. Include the azimuthal velocity variance and both the radial and vertical
   fluxes of radial momentum. This gives the steady estimate.
4. Add the negative time derivative of the integral of ρ W R v_R,
   divided by the final window mass. W is the spatial weight. The primary
   derivative uses the short interval. We vary the interval and fit a
   quadratic through the three epochs as checks.

We compute E before reading the gravity estimates in the comparison
job. The full calculation reproduces the m11h pilot residual in every
window. We use the same units for all terms. To plot an acceleration
we divide each term by the same mass-weighted mean radius. This gives
a radius-weighted mean acceleration and preserves the ratios at a
given window. It need not equal the acceleration at the window centre.
The empirical curve g / [1 − exp(−√(g/a₀))] at baryonic acceleration g
with a₀ = 1.2 × 10⁻¹⁰ m s⁻² only sets the plotting scale.

## How we measure recovery

The principal error is rms(E − L)/rms(L) over the six windows.
The comparison with Q uses the same denominator. We also report
rms(E − L)/rms(Q − L). In a third diagnostic we project the error
onto the separation vector d = Q − L. The signed coefficient
d · (E − L)/(d · d) is zero for an exact recovery of L and one for
an exact recovery of Q. Values above 0.5 imply a smaller rms error
against Q. A large error perpendicular to d can still make a poor
estimate appear closer to one model. No parameter was fitted to
make E match either field. Overlapping windows, grid choices and
repeated views cannot increase the number of independent galaxies.


## Results for all gas

The [median fractional error](results/rar_fire_recovery_1798019/aggregate.csv)
of the steady estimate fell from 35.09% to 4.98% when we included the
short time derivative. The estimate moved closer to L in all five
galaxies. In m11e and m11q the nearer field changed from Q to L.

| Galaxy | Rotation (%) | + thermal (%) | Steady (%) | + time (%) | Along d, steady → time | RMS error / field separation, with time |
|---|---:|---:|---:|---:|---:|---:|
| m11b | 3.27 | 2.49 | 1.57 | 1.06 | 0.094 → −0.026 | 0.031 |
| m11d | 35.42 | 32.10 | 35.09 | 4.98 | −0.725 → −0.032 | 0.113 |
| m11e | 79.67 | 68.82 | 31.82 | 16.73 | 3.936 → −1.698 | 2.421 |
| m11i | 64.21 | 65.61 | 52.38 | 17.96 | −0.879 → −0.207 | 0.313 |
| m11q | 86.20 | 82.72 | 68.60 | 2.64 | 1.262 → 0.017 | 0.060 |

The [six-window errors](results/rar_fire_recovery_1798019/primary.csv)
illustrate why a ranking alone can mislead. In m11e, the short estimate
missed L by 1219 and Q by 1613 (km/s)². The fields differed by just
504 (km/s)². In m11q the corresponding errors were 142 and 2351 for
a separation of 2386 (km/s)². No primary window had an effective count
below 100 or retrograde mean rotation. At 9.75 kpc in m11q the steady
estimate gave −1.17 × 10⁻¹² m s⁻². We include this failed estimate.
The time term brought it to 1.96 × 10⁻¹¹ m s⁻², compared with 1.91
for L and 1.03 for Q in the same units of 10⁻¹¹ m s⁻².

[Force recovery](results/rar_fire_recovery_1798019/recovery.pdf) ·
[Radial profiles relative to the empirical RAR](results/rar_fire_recovery_1798019/rar.pdf) ·
[Accelerations in SI units](results/rar_fire_recovery_1798019/rar.csv)

The wide and quadratic derivatives gave median errors of 8.30% and
2.86%. Both placed all five systems closer to L. In m11e the wide
estimate increased the error to 35.17%, while the quadratic estimate
gave 3.99%. Across the [27 grid and window choices](results/rar_fire_recovery_1798019/robustness.csv)
every derivative placed each galaxy closer to L. The short derivative
reduced the steady error for 21 choices in m11b and all 27 in each
other galaxy. These checks probe correlated changes in the estimator.

### What fails for the neutral gas proxy

Weighting by neutral fraction changes the conclusion for
[m11i](results/rar_fire_corebalance_1797997_3/scores.csv). The primary
error rose from 19.99% to 47.98% and the nearer field changed from
L to Q. Across all 27 choices the short derivative increased the
error by a factor of 1.77–2.97 and placed the estimate closer to Q.
In m11b it helped in 9 of 27 choices. It helped in every choice in
m11d, m11e and m11q. Neutral fraction varies in space and time.
Applying the same conservation equation to this weighted gas omits
terms from changes in the weight and exchange between phases. The
test cannot identify which missing term drives the error.

## What a single velocity map can measure

This exploratory extension follows the first three-dimensional
comparisons. We use the neutral gas proxy and the same fixed geometry
as the [previous projection](fire_donor_slopes_2026-12-21.md).
The calculation has access to the true centre, line of nodes and
inclination (60°). The gas mass times the neutral fraction sets
the brightness. We convolve intensity, first moment and second
moment separately. We add 2u/3 to the line variance as a proxy for
isotropic thermal pressure. The proxy omits compositional variation,
molecular phase selection, line transfer, channel width and noise.
The resulting width need not equal a measured H I linewidth.

We fit the cosine component of the velocity field in rings 0.5 kpc
wide. In each window we average the squared ring speeds with the
observed intensity and radial weight F. We repeat the measurement
for circular motions injected from the two midplane profiles using
exactly the same gas distribution and beam. These two injections
define the comparison for the maps. Their weighting differs from
the intrinsic three-dimensional force test above.

Motivated by [Iorio et al., section 4.3](https://arxiv.org/abs/1611.03865),
we test an isotropic, constant-thickness pressure correction. In the
thin-disc approximation the local term is −R ∂R(Σ σ²)/Σ. Integrating
by parts with area measure R dR gives the following addition to the
window average of squared speed.

    sum_pixels I σ² (2F + R ∂R F) / sum_pixels I F

Here I is the convolved intensity and σ² is the central second moment
at each pixel. The calculation removes the local centroid before
integrating over each ring. Gradients inside the beam can broaden
the line even in a perfectly circular disc. The same estimator on
the two cold circular injections measures this effect. Subtracting
either contribution is a sensitivity test that requires a known
velocity template. It is unavailable as an independent correction
to the data. The method estimates pressure from one map and never
reads a time derivative.

An analytic test with constant and linear surface pressure checks the
integration by parts. The projected speeds of gas and of both circular
injections match the previous six rings within 10⁻⁷ km/s. We report
medians over all eight directions even when the motion is irregular.
The separate regular subset requires the original flux, coherence and
residual cuts, coverage of all six rings and positive fitted speeds.
A galaxy without a qualifying direction has no regular estimate.


## Projected results

With a 2 kpc beam, the pressure correction reduced the median error
against the projected L control in each galaxy. The table reports
[medians and counts](results/rar_fire_maptest_1798062/selected.csv)
over eight directions per galaxy before any kinematic selection.

| Galaxy | Rotation (%) | Corrected (%) | Views closer to L after correction | Regular views |
|---|---:|---:|---:|---:|
| m11b | 4.17 | 3.06 | 8/8 | 8/8 |
| m11d | 37.82 | 25.10 | 6/8 | 0/8 |
| m11e | 73.75 | 49.54 | 1/8 | 0/8 |
| m11i | 63.70 | 31.31 | 8/8 | 0/8 |
| m11q | 93.23 | 68.95 | 0/8 | 0/8 |

At 1 kpc the counts were unchanged. Only m11b passed the regularity
cuts in this five-galaxy sample. The [map comparison](results/rar_fire_maptest_1798062/maps.pdf)
therefore shows how irregular flows can favour Q in a ΛCDM simulation.
It gives no reliable frequency for such a reversal in regular H I discs.
The map cannot supply the time derivative. The gas evolved in ΛCDM,
and Q uses the final baryons of that simulation. This experiment tests
inference from gas motion. A comparison of formation histories still
requires a QUMOND run with its own gas dynamics.

## Reproduction

Grammar jobs 1797976 and 1797985 measured the time series and forces.
Jobs 1797997 and 1798000 reconstructed the forces from the gas.
Job [1798019](results/rar_fire_recovery_1798019/task.py) assembled the
intrinsic results. Jobs 1798045 and 1798053 made the maps, and
[1798062](results/rar_fire_maptest_1798062/task.py) compared them.
All 25 tasks completed with exit code zero. The directories contain
the job scripts, revisions, checksums and compact outputs. The analysis
wrote no full snapshots or backups and used no observed velocities.
