# Why the outer acceleration slope can give a misleading fit in m11c

The [MHD+ comparison](fire_mhd_results_2026-12-21.md) identified one
regular m11c view at 2 kpc beam FWHM, inclination 60° and azimuth 45°.
The gas evolved in ΛCDM. Its fitted acceleration slope was −0.18068
across the four fixed outer rings. The projected QUMOND prediction
was −0.18021 and the total Newtonian prediction was −0.22738.
This analysis follows up that known discrepancy. The four rings
do not pass the original baryonic acceleration match.

[Figure (PDF)](results/rar_fire_blur_1797507/motion.pdf) ·
[Contributions by radius](results/rar_fire_motion_1797467/rings.csv) ·
[Tests of velocity components](results/rar_fire_tilt_1797491/curves.csv)

![Projected rotation, slope, velocity contributions and change with beam width](results/rar_fire_blur_1797507/motion.png)

## How the three velocity components combine

[Grammar 1797467](results/rar_fire_motion_1797467/slopes.csv) projects
the total circular velocity, the QUMOND circular velocity and the
simulated gas separately through the same neutral gas distribution.
We recover the previous three contrasts and slopes to 10⁻¹⁰ for
all eight azimuths at each beam in m11c and m11v. At 7.75–10.25 kpc
the m11c gas in the selected view rotates at 71.75–80.45 km/s.
The predicted speeds are 83.26–92.67 km/s for total gravity and
91.31–102.30 km/s for QUMOND. The agreement in slope coincides with
a substantial error in speed.

The ring estimator is linear in velocity for fixed brightness and
geometry. In each ring let L be the fitted total circular speed and
V the fitted gas speed. The difference is the sum of the projected
azimuthal departure from L, radial motion and vertical motion. For
the logarithmic acceleration we multiply each contribution by

    2 log10(V/L) / (V - L),

using the continuous limit at V = L. This integrates the derivative
along the straight path between the two speeds. We take the same
outer minus inner differences and project onto log10(R_out/R_in)
as in the [slope experiment](fire_outer_slope_2026-12-21.md).
The contributions sum exactly by construction. Other nonlinear
attributions are possible.

| Beam FWHM (kpc) | Residual ratio | Azimuthal | Radial | Vertical | Gas slope |
|---:|---:|---:|---:|---:|---:|
| 0 | 0.390 | +0.349 | −0.696 | +0.857 | +0.478 |
| 1 | 0.234 | +0.077 | −0.520 | +0.592 | +0.069 |
| 1.5 | 0.196 | +0.020 | −0.385 | +0.439 | −0.070 |
| 2 | 0.170 | −0.017 | −0.241 | +0.305 | −0.181 |

The ratio of the RMS velocity residual to the RMS fitted field falls
below 0.20 as we smooth the map. At 2 kpc the net shift from the total
field is +0.04669. At 50 pc rather than 100 pc pixel size, the gas slope
is −0.18054. [Removing the vertical component](results/rar_fire_motion_1797467/subsets.csv)
gives −0.51786 and leaves a smaller discrepancy with the total field.
Removing radial motion alone gives +0.09315. Both large contributions
are needed to approximate the QUMOND slope in this frame.

We also back-project the ring weights using the adjoint beam operator.
The [partition by position](results/rar_fire_motion_1797467/zones.csv)
recovers the same integrated contributions. In the 7–10.5 kpc cylindrical
annulus, gas more than 1 kpc from the reference plane contributes
+0.249 to the vertical term and −0.204 to the radial term. Brightness
from other radii also enters the velocity fit.

## Sensitivity to the reference plane

[Grammar 1797491](results/rar_fire_tilt_1797491/components.csv) keeps the
same observed angles, brightness, rings and circular predictions.
We only change the basis for decomposing simulated velocities. In
1 kpc spherical shells we use either the minor axis of the neutral
mass second moment about the tracked centre or the neutral gas
angular momentum direction. Their [axes differ by 10.36°](results/rar_fire_tilt_1797491/shells.csv)
at 10–11 kpc. Every shell contributing to this view has sufficient
sampling. The component perpendicular to the fixed plane receives
+0.015 from local rotation in the shape basis and +0.203 in the
angular momentum basis. The latter uses gas velocities to define
the plane. We cannot identify a unique physical vertical flow or warp
from this decomposition.

Removing the locally perpendicular velocity gives slopes of −0.496
and −0.292 respectively. Both bring the three contrasts closer to
the total field than to QUMOND. This ordering holds for shell widths
of 0.5, 1 and 2 kpc. Such velocity removal is a numerical experiment.
It is unavailable to an observer with only line-of-sight velocities.

## Would the projected data reveal the bias?

[Grammar 1797507](results/rar_fire_blur_1797507/paired.csv) compares
the three contrasts at 1 and 2 kpc. For each model we subtract its
predicted change from the gas change and take the RMS over contrasts.
We divide the smaller RMS by the 2 kpc separation of the two models.
The selected view gives 2.91. Across eight views the median ratio is
0.054 for Core m11b, 4.45 for MHD+ m11c and 0.431 for MHD+ m11v.
The denominator can be small. This ratio alone cannot establish
statistical significance.

[Grammar 1797521](results/rar_fire_nested_1797521/tests.csv) starts
from one 1 kpc map and smooths it with a Gaussian of FWHM √3 kpc.
The same white pixel noise feeds both resolutions. We propagate the
two unnormalised moment errors through the adjoint kernels to form
their full covariance across rings and beams. As in the earlier
[noise model](fire_observed_contrasts_2026-12-21.md), S/N refers to
the peak integrated brightness at 1 kpc. We assume independent
Gaussian channel noise on a symmetric velocity window.

[Grammar 1797526](results/rar_fire_sides_1797526/tests.csv) instead
uses the 2 kpc map over the full 7.5–10.5 kpc annulus. We project
the residual from one fitted rotation coefficient onto the absolute
cosine and sine of disc azimuth, including the inclination factor.
The first compares the two sides of the rotation field and the second
measures the component in quadrature with rotation. We normalize both
by the projected rotation signal. We calibrate the residuals against
each projected circular model because the brightness is asymmetric.

For both experiments, 8,192 Gaussian draws calibrate the mean,
covariance and empirical 95th percentile of squared Mahalanobis
distance for each circular control. Another 8,192 draws evaluate
the frequency of exceeding both thresholds simultaneously. We use
only trials with positive required denominators and rotation signals
in all three injections. Especially at S/N 10 this conditioning can
remove many trials. Each experiment uses its own noise seeds and
reuses the same noise across models. Neither has observed velocity
data or a blind sample of independent galaxies.

| Peak S/N | Beam change, gas flagged | Two angular residuals, gas flagged | Two angular residuals, total control flagged | Two angular residuals, Q control flagged |
|---:|---:|---:|---:|---:|
| 30 | 7.4% | 8.8% | 5.0% | 3.5% |
| 100 | 7.6% | 17.7% | 4.8% | 3.4% |
| 300 | 14.5% | 78.9% | 4.8% | 3.4% |
| 1000 | 85.0% | 100% | 4.6% | 3.5% |

The table is for the selected direction. At S/N 100 the [median
over all m11c azimuths](results/rar_fire_sides_1797526/summary.csv)
is 94.3% for the two angular residuals. The one regular direction is
the least detectable. A low residual can therefore conceal substantial
gas motions even with a known centre, geometry, mass distribution
and brightness model. These tests flag departures from two circular
templates. They do not show which gravity law governs a real galaxy.
Future independent comparisons should carry the uncertainty from gas
motions into the model comparison and preserve the absolute speed test.
