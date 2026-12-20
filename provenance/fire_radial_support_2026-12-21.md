# Where does the information in four outer rings come from?

In FIRE-2 m11b, four rings appear to distinguish two circular speed
predictions even after fitting a smooth velocity gradient. Most of
this information depends on velocities outside the annulus. For
a 2 kpc beam and peak S/N 100, the median probability of recovering
the injected field falls from 85.1% to 50.3% when the regions inside
7.5 kpc and beyond 10.5 kpc have independent fits. Even with twelve
rings and exact knowledge of neighbouring speeds, the probability
reaches only 53.3%. Fixing the local gradient raises it to 90.1%.

[Figure (PDF)](results/rar_fire_radial_1797662/radial.pdf) ·
[Forecasts for three force meshes](results/rar_fire_radial_1797662/forecast.csv)

![Classification for fixed and free velocity gradients](results/rar_fire_radial_1797662/radial.png)

Each point is a median over eight azimuths of one host at 60° inclination.
Fixed and free refer to an extra logarithmic tilt in speed. The dashed
line marks chance. The two legends apply to both panels. The all-radii
calculation uses each circular model throughout the three-dimensional
gas aperture. The local calculations use only the difference generated
at cylindrical radii from 7.5 to 10.5 kpc. All include the same projected
gas, beam and noise. Results refer to circular injections. Native gas
velocities enter the separate diagnostic below.

## What was measured

We use the FIRE-2 total Newtonian field including dark matter and the
static QUMOND field of the same baryons. These are exploratory tests
of [fixed physical radii](fire_mhd_plan_2026-12-21.md) after inspecting
the [m11c gas motions](fire_mhd_motion_2026-12-21.md). Only m11b
meets the original outer acceleration match. We include irregular
views to show the limits of the method. No new galaxy velocities
were opened. The tests do not supply independent QUMOND hydrodynamics.

[Grammar 1797638](results/rar_fire_harm_1797638/angles.csv) sums the
unnormalised first velocity moment in 0.5 kpc rings at 7.75, 8.25,
9.75 and 10.25 kpc. We use the constant and sine and cosine terms
through order three. We project every velocity through the same
neutral gas. We assume its true three-dimensional distribution,
orientation and centre are known. Peak S/N refers to the integrated
brightness peak at 1 kpc FWHM. Independent white noise in symmetric
5 km/s channels from −100 to +100 km/s sets the moment noise scale.
We do not clip the input velocities. We convolve the signal and noise
with the same Gaussian at each beam. The two beams are separate forecasts.

We whiten all 28 measurements with the covariance of the convolved
weights. The fit removes a systemic velocity term and a multiple of
the mean of the two circular templates. A free slope also removes
the response to multiplying that mean speed by ln(R/9 kpc) before
projection. This is a common linear nuisance space. It differs from
fitting a power law to recovered ring speeds. Let d be the residual
distance between the models in noise units. For equal prior probabilities
and Gaussian noise the probability of correct classification is Φ(d/2).
The velocity component orthogonal to both the nuisance terms and the
model difference gives an independent chi-square check. We verified
the probabilities with [8,192 draws per case](results/rar_fire_harm_1797638/controls.csv)
on the finest force grid. The two MHD+ hosts also reproduce the earlier
[ring speeds](results/rar_fire_harm_1797638/speeds.csv) to 10⁻⁷ km/s.

In the previously selected regular view of m11c at 45° and 2 kpc,
the gas evolved in ΛCDM. With the extra tilt fixed, its mock field
selects QUMOND with probability 99.94% at S/N 100. The independent
residual test flags a poor fit with probability 99.25% at a 5% false
alarm rate. The probability of a QUMOND choice with no flag is 0.75%.
At S/N 30 it is 71.4%, but even the circular injections have only
53.5% accuracy. Template choice alone gives a misleading indication
of the force. These probabilities assume exact tracer weights.

## Removing information from nearby radii

[Grammar 1797644](results/rar_fire_zones_1797644/regions.csv) splits
the gas by true cylindrical radius before projection. It fits a
separate mean amplitude and optional tilt in each region and removes
the difference between the two templates in each of the two exterior
regions. Only the annulus then contributes to the model difference.
This projects out specific circular velocity terms. Arbitrary gas
motion outside the annulus can still bias the result. Signed contributions
in the unrestricted fit can cancel and can exceed one. They are not
fractions of the flux. The four original output tables were reproduced
byte for byte.

[Grammar 1797656](results/rar_fire_window_1797656/bound.csv) independently
recomputes the local distance by QR decomposition on the input pixel
grid and a least-squares fit. It fills the two missing rings and extends
coverage to twelve consecutive rings from 6 to 12 kpc. A second experiment
fixes the exterior speeds exactly and uses identical exterior signals in
both injections. This bounds performance within this measurement scheme.
It does not bound other tracers, estimators or measurements.

| Host | 2 kpc beam, four rings, global | Four rings, local | Twelve rings, local | Twelve rings, local with neighbours known |
|---|---:|---:|---:|---:|
| m11b | 85.1% | 50.3% | 53.0% | 53.3% |
| m11q | 51.7% | 50.0% | 50.1% | 50.1% |
| m11c | 51.1% | 50.0% | 50.1% | 50.1% |
| m11v | 75.4% | 50.6% | 52.3% | 52.4% |

All rows allow the extra tilt. [Grammar 1797662](results/rar_fire_radial_1797662/forecast.csv)
uses the 512³ grid in 64 kpc and checks the medians against 256³ in
64 kpc and 384³ in 96 kpc. For m11b the last column spans 53.12–53.27%.
The median peak S/N needed for 90% in that case is about 1,560 if
only the Gaussian noise changes. This extrapolation ignores systematic
errors. For new tests, quantify the signal left after fitting a local
tilt and allowing for neighbouring emission before selecting radii
from the baryon maps. Report the broad slope separately. The m11b
[intrinsic difference at equal acceleration](fire_equal_acceleration_2026-12-21.md)
still exists in the simulated force fields.
