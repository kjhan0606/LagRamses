# Can stellar images constrain the inclination at two radii?

None of the four [preselected fields](stellar_rings_plan_2026-12-21.md)
meets the illustrative 2° stability test in both radial windows.
J132019−123420, the positional match to NGC 5088, passes in the
outer window alone. Its stars appear flatter in both windows than
the fixed Spitzer S4G aperture suggests. The original holds remain.
We used no observed rotation data.

![Apparent stellar axis ratios in two annuli for each image](results/rar_stellar_rings_1799109/shapes.png)

Points show the fitted minor to major axis ratio. The lines span the
centre, background, window and sector tests. Open circles mark fits
that fail at least one support criterion. The dashed line marks the
fixed S4G aperture for NGC 5088. The lines are sensitivity ranges.

[Grammar 1799109](results/rar_stellar_rings_1799109/) applied the
[H I selection](results/rar_p2_hi43_1789516/README.md) outside
the DR10 footprint. All four fields have earlier imaging exposure,
and NGC 5088 also has previous conditional forecasts. They do not
constitute a new confirmatory sample.

| WALLABY field | 2–4 beams | 4–6 beams |
|---|---|---|
| J100550−441338 | The g estimate varies by 6.3° under sector deletion. The z fit lacks support. | Both scale lengths hit the upper limit. |
| J100916−431959 | Both fits reach the lower axis ratio limit. | Both fits reach the same limit. |
| J130213−145817 | The g and z inclinations differ by 5.4°. | The difference is 3.0°. |
| J132019−123420 | The g scale length reaches the upper bound. The z and infrared inclinations differ by 3.6°. | All three bands agree within 1.74°. |

## What the images measure

[SkyMapper g and z](results/rar_p2_gz17_1789531/README.md) and
[Spitzer 3.6 micron](results/rar_p2_s4g5088_1789637/README.md)
images provide stellar shapes. We grouped unmasked pixels into
3 arcsec cells, took the median and required half the cell area.
We selected cells at the same sky positions with the outer z
ellipse at two to four and four to six H I beam widths. In each
window we fitted an exponential with free scale and amplitude,
axis ratio and position angle, plus a tilted background plane.
These fits use a robust loss and do not model the optical PSF.
[Noiseless test images](results/rar_stellar_rings_1799109/recovery.csv)
with the measured coverage recovered all 18 input ellipses within
0.00001 in axis ratio and 0.001° in position angle. This checks
coordinates and the estimator for the assumed intensity law.

[Fit variants](results/rar_stellar_rings_1799109/details.csv)
change to a flat background, adopt the g centre or use H I
orientation for the fitting window. We also omit each of eight
pairs of opposing sectors. The jackknife scale is the square root
of seven times the population variance of the eight estimates.
We require at least 80% nominal area and six cells in each paired
sector, a gradient above twice its jackknife scale and all 12 fits
converged away from their bounds. The 2° criterion applies to the
jackknife scale, the largest individual shifts and the inter-band
range. These diagnostics share the same pixels.

The [fitted values](results/rar_stellar_rings_1799109/summary.csv)
assume an intrinsic stellar axis ratio of 0.2. For NGC 5088 the
outer measurements are 75.31° in g, 73.57° in z and 73.76° at
3.6 microns. The last angle ranges from 71.0° to 76.3° if the
intrinsic thickness ranges from 0.1 to 0.25. The 1.74° agreement
does not establish 2° accuracy for the gas. If the intrinsic thickness exceeds the fitted axis ratio, the
reported 90° limit in the sensitivity column is unphysical and must
be discarded. The inner infrared
estimate is 75.15°. Neither infrared window gives the 66.01°
derived from the global aperture. This discrepancy occurs even
within the same band. These data cannot determine the cause.

## Recomputing the RAR with the new ellipses

The [follow-up plan](ir5088_plan_2026-12-21.md) uses the prior
[ring 3 contrast](results/rar_p2_s4g_force_1790220/README.md).
Ring 3 lies at 30.03 arcsec. We subtract the line through rings 2
and 4 in log acceleration versus log radius. The gap is the QUMOND
contrast minus the Newtonian disc plus NFW contrast. We computed
all eight triplets, with 4,096 paired distance and halo draws per
model. The dark matter follows the existing photometric halo prior.
It does not come from a cosmological zoom of this target.

[Grammar 1799144](results/rar_ir5088_1799144/) held the S4G centre
fixed and used each supported stellar ellipse in turn for the
whole galaxy. IR0 and IR1 denote the inner and outer infrared fits.
They represent separate constant orientations. The H I model uses a
thin gas disc and the stellar inclination. We refitted the integrated
H I map with the same strong smoothing in every case. The [geometry
table](results/rar_ir5088_1799144/geometry.csv) records the fits. The
[side-to-side imbalance](results/rar_p2_s4g_sides_1789836/README.md)
and the earlier dependence on the smoothing penalty remain unresolved.

The main calculation scales the 20 original S4G annular fluxes by
the ratio of measured light in new and original elliptical apertures.
Each flux uses unmasked mean surface brightness times analytic area.
We normalize to the original enclosed light within ten beams. A
control changes only the H I profile. We propagate the resulting
stellar and gas densities through two periodic Poisson solves.
The reference grid has 512 cells per axis over 64 beams. We also
halve the box at fixed spacing, then halve the spacing in that
smaller box for P3, IR0 and IR1. All six P3 cases reproduce the
earlier acceleration profiles and the local median gaps. The
[projected speeds](results/rar_ir5088_1799144/gravity.csv) refer
to each model's own major axis, before beam smearing or pressure
support. They do not predict velocities at exactly the same sky
pixels.

### Where the aperture correction fails

The median sky from eight sectors at 12–14 beams is 0.09735 MJy/sr
and the scaled median absolute deviation is 0.00173 MJy/sr. The
faintest original annulus has raw intensity 0.09848 MJy/sr. The
higher background therefore gives negative net light in that
aperture. Job 1799130 stopped at the positivity check. The
high-background ratio remains undefined. We instead tested all
three sky levels with the [direct infrared profiles](results/rar_ir5088_1799144/photometry.csv),
which bypass the old annular denominator and use the new annular
intensities normalized to the same total P3 light. This changes the
radial calibration. Compare the sky variants to the direct profile
at the central sky value. No negative flux was clipped.

### What changes at 30 arcsec?

Each entry is the median difference in local log acceleration
contrast in dex. [All 40 calculations](results/rar_ir5088_1799144/ring3.csv)
give negative medians. Parentheses in the IR1 row show the 16th and
84th percentiles under the adopted distance and halo distributions.

| Aperture or treatment | M/L = 0.5 | M/L = 0.7 |
|---|---:|---:|
| Published P3 | −0.00803 | −0.00651 |
| IR0 | −0.01170 | −0.00931 |
| IR1 | −0.01249 (−0.01631, −0.00920) | −0.00996 (−0.01326, −0.00734) |
| IR1 gas only | −0.00741 | −0.00603 |
| IR1 direct light | −0.01355 | −0.01084 |
| IR1 direct, high sky | −0.01338 | −0.01072 |
| IR1 direct, low sky | −0.01372 | −0.01096 |

At M/L = 0.5, changing the H I profile alone moves the gap towards
zero. Reassigning the stellar light as well makes it more negative.
For IR1 the gap changes to −0.01220 dex in the smaller box and
−0.01298 dex on refining this box. The change from P3 to IR1
exceeds either of those numerical shifts.

Changing from P3 to IR1 at the same M/L lowers the baryonic
acceleration from 6.54 × 10⁻¹¹ to 5.56 × 10⁻¹¹ m/s². The median projected
QUMOND speed changes from 106.03 to 104.67 km/s. The median
projected speed difference between QUMOND and disc plus halo
decreases from 5.78 to 4.41 km/s. The speed difference at one
radius and the contrast with its neighbours answer different
questions. A more pronounced contrast does not imply a larger
velocity difference at the middle radius.

## Comparison with the empirical RAR

[Grammar 1799178](results/rar_rar5088_1799178/rar.csv) evaluated
g_RAR = g_bar / [1 − exp(−√(g_bar/g†))] with g† = 1.2 × 10⁻¹⁰ m/s²
on the ten radii of each calculation. We reconstructed the paired
halo draws and checked the median projected speeds and all 320 local
contrasts against the previous job. The zero line in the figure is the
empirical relation. Both sets of points are model predictions. Shaded
regions cover the 16th to 84th percentiles for the disc plus NFW model.
The QUMOND predictions come from the field equation.

![Predicted acceleration residuals in two orientations](results/rar_rar5088_1799178/residuals.png)

[Vector figure](results/rar_rar5088_1799178/residuals.pdf)

At ring 3 and M/L = 0.5, the QUMOND residual changes from −0.0294
to −0.0373 dex as we change from P3 to IR1. The median disc plus
NFW residual changes from −0.0789 to −0.0754 dex. At IR1 the
paired log acceleration difference at this radius has a median
of +0.0381 dex with a 16th to 84th percentile interval of
−0.0195 to +0.0867 dex. It spans zero even though the local
three-ring contrast has a consistent sign. The two statistics
use the same model draws. Neither is a detection in observed data.

**Decision.** Among [all ring pairs](results/rar_rar5088_1799178/matched.csv)
within each of the 40 calculations the smallest absolute difference in
log baryonic acceleration is 0.0657 dex. With at least two beam widths
between samples the minimum is 0.1757 dex. No pair satisfies the
0.03 dex criterion on this grid. Keep this example for studying the
effect of stellar deprojection. It cannot supply the proposed equal
acceleration comparison or justify opening the observed velocities.
