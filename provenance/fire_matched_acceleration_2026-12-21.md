# Projecting both rotation curves through the same beam

## What changed

The [initial comparison](fire_projected_rotation_2026-12-21.md) paired
the gas velocity measured from a blurred map with the intrinsic circular
speeds. For m11b a 2 kpc beam changed the ordering at 45° and 225°.
We now apply the same projection, gas weights, beam and ring fit to the
two model curves. The two reversals disappear. [The individual fits](results/rar_fire_matched_1797114/views.csv)
give the following RMS differences, in km/s, for the same 19 rings.

| Azimuth | Intrinsic total | Intrinsic QUMOND | Projected total | Projected QUMOND |
|---|---:|---:|---:|---:|
| 45° | 8.81 | 7.69 | 6.16 | 8.12 |
| 225° | 9.15 | 7.34 | 6.60 | 7.75 |

Total denotes Newtonian gravity from the stars, gas and dark matter of
the ΛCDM simulation. QUMOND uses the same stars and gas. The gas supplies
the same neutral fraction weights in each projection. We assume the true
three-dimensional distribution, known centre, gas axis and systemic
velocity. The two templates prescribe circular motion at each cylindrical
radius throughout the gas layer. They omit pressure support and noncircular
flows. No gas velocity enters the predicted speed amplitude.

At 50 pc pixels the [median RMS across eight azimuths](results/rar_fire_matched_1797114/summary.csv)
is smaller for total gravity at all three beam widths in m11b. The last
two columns report the response to a peak in the intrinsic circular speed.
They measure the fraction of the local speed contrast that survives.
For each peak we subtract the mean of the speeds 1 kpc to either side,
then divide by that same contrast before projection. We take the median
over injected positions within each view and then over views.

| Beam FWHM (kpc) | Total (km/s) | QUMOND (km/s) | 1 kpc peak | 2 kpc peak |
|---|---:|---:|---:|---:|
| 0 | 4.12 | 10.65 | 0.600 | 0.769 |
| 1 | 3.97 | 10.42 | 0.327 | 0.525 |
| 2 | 3.67 | 9.97 | 0.113 | 0.258 |

The injected peaks are Gaussian with unit amplitude and the indicated
FWHM. Even with zero beam width, projection through a thick gas layer
and finite radial bins mix different radii. A localized contrast can
be weak even when the overall speed discriminates between the templates.
In the disturbed pilot m11e, QUMOND remains closer in all eight directions
at 1 kpc but both median RMS discrepancies exceed 50 km/s.

## Comparing accelerations within one galaxy

For two radii a < b we evaluate

    D = log10[g(b)/g(a)] = 2 log10[V(b)/V(a)] + log10(a/b).

A common multiplicative speed calibration cancels. Radius-dependent
velocity biases remain. This is an exploratory statistic. We had seen
the gas velocities and inspected the baryonic profile before choosing the
matching tolerances. The [pair list](results/rar_fire_pairs_1797124/candidates.csv)
uses only Newtonian baryonic accelerations and the existing numerical
and sampling criteria. We require a separation of at least 2 kpc and a
difference in log10(g_bar) of at most 0.03 dex on all three grids.
A view receives a score only when both measured speeds are positive
in every supported pair. Pairs can share radii.

In m11b eight pairs qualify. At a beam width of 1 kpc, the median
RMS error in D is 0.063 dex for projected total gravity and 0.087 dex
for projected QUMOND. Each model has the smaller error in four views.
The split persists at zero and 2 kpc beam width and with tolerances of
0.01 and 0.05 dex ([three and fourteen pairs](results/rar_fire_pairs_1797124/summary.csv)).
The overall rotation curve and this differential test answer different
questions. They do not supply independent evidence.

![m11b projected rotation curves and acceleration ratios](results/rar_fire_sign_1797131/rotation.png)

In the [figure](results/rar_fire_sign_1797131/rotation.pdf), small points
on the left give individual sightlines and diamonds give their medians.
Positive differences favour total gravity. The right panel shows medians
and ranges over azimuth at 1 kpc beam FWHM. The bars describe viewing
geometry alone. They are not statistical confidence intervals.

## An exploratory signal in the outer disc

Three of the eight pairs stand out in the outer disc. The gas and the total
field both give decreasing acceleration. QUMOND predicts an increase.
Here are the [median differences](results/rar_fire_pairs_1797124/pairs.csv)
in dex at 1 kpc FWHM. The g_bar column uses the intrinsic baryonic field.
The other columns use projected speeds. The last column gives the minimum
differential error bound per ring over all tested configurations.

| Radii (kpc) | Δlog g_bar | Gas D | Total D | QUMOND D | Margin (km/s) |
|---|---:|---:|---:|---:|---:|
| 7.75–9.75 | −0.0168 | −0.072 | −0.076 | +0.021 | 0.685 |
| 7.75–10.25 | −0.0141 | −0.086 | −0.092 | +0.029 | 1.079 |
| 8.25–10.25 | −0.0001 | −0.068 | −0.070 | +0.028 | 0.943 |

For each pair the signs persist across eight azimuths, 50 and 100 pc
pixels, zero, 1 and 2 kpc beam widths, and three force meshes. All cases
use the same input galaxy. The three pairs share four radii and were
identified after examining the results. These are candidates for a
prospective test, with no independent detection significance.

The [margin calculation](results/rar_fire_sign_1797131/summary.csv)
asks how small a bounded error in each fitted gas speed could change which
model is closer in D. For a tie at the midpoint d of the two predictions,
the required ratio is k = sqrt(b/a) 10^(d/2). The smallest common bound
on each speed error is |V(b) − k V(a)|/(1+k). Equal and opposite errors
attain it. We verify the tie by direct substitution. The smallest margin
for preserving the measured negative sign itself is 1.51 km/s across
the three outer pairs. A ranking can therefore change while the inferred
slope still has the same sign. This deterministic calculation holds
geometry and model speeds fixed. It supplies no noise probabilities.

## Scope and reproducibility

- [Grammar 1797098](results/rar_fire_extended_1797098/) sampled the
  azimuthally averaged radial forces every 125 pc to 20 kpc. At the
  original 20 radii the results agree with both previous force tables.
  We compare 512 and 256 cells per side in a 64 kpc periodic cube, and
  384 cells in a 96 kpc cube. A common smoothing length of 250 pc
  applies throughout. Varying the box does not test missing mass beyond
  the spherical aperture. That issue is especially relevant in the
  outer disc.
- [Grammar 1797108](results/rar_fire_response_1797108/) applied the
  symmetric beam to the weights of the annular velocity fit. The resulting
  matrix maps any tabulated circular curve to its estimated speeds.
  It uses piecewise linear interpolation in speed with zero at the centre.
  Direct summation reproduces all 4,800 pairs of previously measured
  gas and azimuthal coefficients within 8 × 10⁻¹³ km/s. An independent
  forward projection of a curve with a localized peak agrees within
  10⁻⁸ km/s. The compressed matrices remain on GPFS with a recorded hash.
- [Grammar 1797114](results/rar_fire_matched_1797114/) reproduced the
  previous RMS differences before matching the model predictions. The
  same ring masks apply to both predictions and to both comparisons.
  [Grammar 1797124](results/rar_fire_pairs_1797124/) and
  [1797131](results/rar_fire_sign_1797131/) provide the pair selection,
  individual ratios, margins and figure. Each directory includes the
  source revision, runner and checksums.
- These are external FIRE-2 ΛCDM galaxies. The QUMOND calculation changes
  the force law at fixed baryonic density. It does not evolve the gas.
  No observed target velocities entered this analysis. Before testing
  an independent sample, specify the radial selection without reference
  to gas velocities, check the mass aperture and propagate uncertainties
  in disc geometry, gas support and correlated velocity errors.
