# IC 1954 angular response with H I intensity weighting

This imaging experiment asks how the restoring beam and the distribution
of H I change a model difference before comparison with any measured
velocity. The [earlier experiment](results/ic1954_blind_1777113/README.md)
applied a covariance model to a force contrast. Here the response
operator acts on the velocity field itself. The two results have
different units and different interpretations. The five radii and
angular response are exploratory. They do not change the original
three-ring test or its weights.

## Inputs and comparison

The inputs comprise S4G light, MHONGOOSE H I integrated intensity,
a source mask, primary beam and PHANGS CO integrated intensity.
The catalogue and infrared centres differ by 1.70 arcsec. The H I
and infrared geometries differ in position angle by 18.53 degrees.
We use all four combinations and the baseline CO conversion. The
mass calculation uses signed flux with the original redistribution
of negative annuli. Only positive H I intensities in the source mask
enter the weighting of the projected velocities.

We sample the Newtonian and QUMOND accelerations from the same
three-dimensional mass distribution. The box spans 64 kpc with
256 or 512 cells per side. We subtract the acceleration at the
origin for each model and remove the azimuthal mean of each polar
force component. This deliberately excludes the radial monopole.
Adding a centred spherical halo changes no angular force coefficient
in this calculation. We impose a common flat circular speed of
120 km/s so the two transfer operators also have the same angular
frequency and shear. This speed comes from the earlier sensitivity
experiment. We use both rotation senses. None of these steps fits
the circular speed or selects a physical halo from a cosmological
population.

The [response calculation](tools/disc_linear_response.py) integrates
the linear pressureless equations for 10 and 25 Myr, starting from
zero perturbations. The angular forcing is fixed in the inertial
coordinates of the disc and turned on at the start. We project
u sin(φ) + v cos(φ) with the factor sin(i) from the corresponding
photometric inclination. Reported velocities are on the sky.

## What the beam and fits measure

At 40, 56, 72, 88 and 104 arcsec we use nine angles from −22.5 to
+22.5 degrees relative to the major axis and their opposites.
At each of the 90 positions we evaluate both a point sample and

    V_b = Σ B_j I_j V_j / Σ B_j I_j .

B is an elliptical Gaussian in sky coordinates with FWHM
8.049 × 7.090 arcsec at position angle 84.13 degrees. We truncate
it at five standard deviations. The H I image already has finite
resolution. Using it as a weight approximates the unknown intrinsic
intensity and does not deconvolve the data. A normalized constant
map remains constant. We subtract the opposing measurements and
divide by two, leaving 45 equally weighted differences. This
operation removes a constant velocity.

We fit both first-harmonic coefficients at the five radial knots
with linear interpolation and constant extrapolation. A second fit
adds the third harmonic to allow a projected bisymmetric flow.
The fit functions pass through the same beam, weighting and
opposing-ray subtraction as the signal. We compare residuals from
the two designs separately. The rms over the 45 entries is a
model difference. Beam overlap and the shared mass map preclude
treating those entries as independent measurements.

## Numerical results

Grammar 1793892 failed during Python startup because two installations
supplied different parts of the standard library. After clearing the
module paths, [1793898](results/ic1954_planes_1793898/) at cfe87cdb
reproduced the 1,232 radial records, 160 predictions and 72 matching
records for the baseline molecular mass from 1775038. Each of the
eight cases supplied a Newtonian and QUMOND midplane. The manifests
identify the separate arrays kept on Grammar.

[1793907](results/ic1954_beam_1793907/report.txt) at 6b3c09b4 checked
the frame and inward acceleration against both rays of every sampled
pair. The common response integrator passed the resonance test and
the direct ring fits. Its largest discrepancy against direct time
integration of synthetic modes was below 10⁻¹² km/s.

| Myr | Terms fitted | Point rms | Beam rms | Beam / point |
|---|---|---:|---:|---:|
| 10 | First | 0.0447–0.2522 | 0.0268–0.2357 | 0.543–0.934 |
| 10 | First and third | 0.0242–0.0374 | 0.0130–0.0192 | 0.464–0.589 |
| 25 | First | 0.1074–0.4553 | 0.0879–0.4345 | 0.788–0.954 |
| 25 | First and third | 0.0227–0.0301 | 0.0120–0.0185 | 0.412–0.711 |

The ranges span the eight geometry and rotation combinations on the
512 mesh. Units are km/s except for the ratio, which compares each
case with itself. The rms of the change in the beam residual vector
from 256 to 512 was at most 0.0138 km/s for the first fit and
0.00343 km/s for the second. Halving the angular and radial sampling
intervals on the finer grid changed them by at most 0.000087 and
0.000036 km/s. These comparisons do not establish convergence in
box size, thickness or molecular mass. In the second fit the largest
condition number was 124.3, compared with 5.93 in the first. The
limited azimuthal range can make individual coefficients uncertain.

## Velocity differences allowed in the comparison

[Grammar 1793924](results/ic1954_cap_1793924/report.txt) bounded the
third harmonic of the projected difference before beam averaging.
At each radial knot the cosine and sine coefficients lie in a disc
of radius L in km/s. Each harmonic keeps a separate limit. The
piecewise linear interpolant then obeys the same bound everywhere
between the knots. This is a sensitivity parameter, with no prior
on its value from IC 1954.

For the first calculation we project away the unconstrained first
harmonic. For the joint calculation we work directly with all 45
samples. Let y denote the target and A the corresponding design.
Each pair of columns A_j refers to one knot and one harmonic.
Any feasible coefficient vector gives an upper bound on the minimum
residual norm. For any unit vector u the expression

    uᵀ y − L Σ_j ||A_jᵀ u||₂

gives a lower bound. We use the direction of the fitted residual
and divide both bounds by √45 to obtain rms units. We also test
the fit on an orthogonal design with an analytic solution.

With the first harmonic free, the largest gap between the two
bounds was 3.27 × 10⁻⁸ km/s or less across both grids. In the
512 cases after 25 Myr, allowing at most 1 km/s in the third harmonic
left 0.0122–0.2768 km/s rms. An unconstrained fit required peak
third-harmonic differences of 0.888–3.333 km/s and peak first-harmonic
differences of 1.415–6.457 km/s. We therefore also limit the first
harmonic. These are differences between two allowed velocity fields,
not the amplitudes of the motions of one galaxy.

## Joint limits and interpretation

[Grammar 1793932](results/ic1954_joint_1793932/joint.json) applies
the same cap L separately to the first and third harmonics at every
knot. The maximum gap in the rms bounds was 1.68 × 10⁻⁷ km/s or
less. Where the unconstrained solution met the caps, the joint
calculation recovered its residual. At 25 Myr the 512 mesh gave
the following results. All velocities are in km/s.

| L | Range of residual rms over the eight configurations |
|---:|---:|
| 0.25 | 0.142–4.436 |
| 0.5 | 0.037–4.032 |
| 1 | 0.014–3.237 |
| 2 | 0.013–1.769 |
| 3 | 0.012–0.664 |
| 5 | 0.012–0.121 |
| 7 | 0.012–0.019 |
| 10 | 0.012–0.019 |

The [figure](results/ic1954_joint_1793932/joint.pdf) separates the two
choices of disc geometry. Four curves per geometry cover the two
centres and both rotation senses. At L = 1 and 25 Myr, the H I
geometry gives 1.985–3.237 km/s. The infrared geometry gives
0.0143–0.0293 km/s. This sensitivity persists at both centres.
Changing the geometry changes the deprojection of the mass map,
the sampled sky locations, the projected velocity and the beam
weights together. These runs do not isolate any one of those effects.

A large residual at one orientation does not establish a robust
discriminator. The choice of geometry must be supported independently
of which force model benefits. The two times and caps test sensitivity.
No observed velocity, fitted line width or spectral cube entered
this analysis. The mass maps have finite resolution. In addition,
a static perturbation of a cold flat rotation curve excludes warps,
pressure, shocks and the response of a live halo. This experiment
cannot establish a preference between QUMOND and ΛCDM. The next
observational test needs synthetic H I data with independent noise
and a recovery of the geometry and velocities together.

## Why do the two image orientations differ?

[Grammar 1793956](results/ic1954_shape_1793956/shape.json) at e0427d7c
replicated the original position angle of 42.17° and axis ratio of
0.5822 in the lower resolution H I image (r05). The calculation uses
the main connected component of the positive integrated intensity.
With east and north offsets about its intensity centroid, let
z = north + i east. The position angle east of north is half the
argument of Σ I z², modulo 180°. We split this sum at a **projected**
radius of 104 arcsec about the survey position. Both terms use the
same centroid. The fractional contribution projects the complex
moment on the global direction and divides by the full moment.
These are circular sky apertures. The five kinematic test rings
use deprojected disc radii.

| H I image | Global PA | Inside 104″ | Outside 104″ | Outer flux | Outer share of global quadrupole |
|---|---:|---:|---:|---:|---:|
| r05 | 42.17° | 58.70° | 28.43° | 11.33% | 55.59% |
| r00 | 45.94° | 58.78° | 30.65° | 8.25% | 44.86% |

The outer gas carries a large weight because second moments scale
with squared radius. Both resolutions give a similar inner angle.
The two images share the same target. They do not count as two
independent galaxies. The S4G catalogue angle of 60.7° comes from
an outer isophote with a semimajor axis of 121.8 arcsec.

For a comparison on the same sky annuli, we take antipodal means of
the brightness at one-degree intervals. At each of 16 radii per
annulus we fit a constant and both sine and cosine coefficients of
orders two and four. We average the coefficients before evaluating
the angle. We exclude masked stellar pixels and require at least
70% of the opposite pairs at each radius. In H I we use the signed
intensity of the selected source and set positions outside its mask
to zero. We also repeat the measurement after clipping negative
intensity. A masked synthetic field recovered the input phase and
amplitude. Incomplete and constant fixtures gave no angle.

At 56 and 72 arcsec the survey-centred stellar and H I angles
all lie between 62° and 64°. At 104 arcsec the infrared angle is
62.50°, compared with 52.27° (r00) and 51.37° (r05). The H I masks
cover only 55% and 86% of that sky annulus. Declining coverage,
spiral structure and intrinsic asymmetry limit a geometric
interpretation. The change in the brightness axis alone cannot
establish a tilted orbital plane or a warp.

## The same sky positions for all mass models

We now use two fixed sets of 90 sky positions, both about the
survey centre. The first follows the original H I geometry. The
second follows the infrared geometry. Within each set we use the
same H I pixels and the same weights for all models. Both positions
of the physical centre remain possible. At each contributing
pixel we evaluate the perturbations and the fitting functions in
the coordinates of the trial disc. We keep the 25 Myr time and
the two rotation senses from the previous experiment.

[1793972](results/ic1954_sky_1793972/report.txt) at 432ef410
recovered all 64 overlapping fits at the survey centre.
[1793963](results/ic1954_cross_1793963/) at e3560b36 added the two
crossed angle and axis-ratio combinations and both axis ratios at
the inner H I angle. We use the angle inside 104 arcsec from r05
as an exploratory alternative. It was chosen after inspecting the
earlier predictions. These are 16 additional static solves including
both centres and both meshes.

[1793983](results/ic1954_sky_1793983/report.txt) used 432ef410 on
all six geometries. The table gives the range over both axis ratios,
both centres and both rotation senses on the 512 grid. The first and
third harmonics each have a limit of 1 km/s at each radial node.
The upper and lower rms bounds differ by at most 7.08 × 10⁻⁷ km/s.

| Position angle | H I sky positions (km/s) | Infrared sky positions (km/s) |
|---|---:|---:|
| Global H I, 42.17° | 1.914–3.418 | 1.647–3.860 |
| Inner H I, 58.70° | 0.064–0.106 | 0.016–0.084 |
| Infrared, 60.70° | 0.041–0.056 | 0.014–0.036 |

The ranges for the global angle stay well above those for the other
two angles even at the same sky positions. Changing the mesh from
256 to 512 changes the capped rms by at most 0.096 km/s for the
global angle and 0.014 km/s for the other two. The small differences
between the inner and infrared choices merit caution. Changing the
position angle changes the deprojection of the stars and gas, the
subsequent gravity solution and the velocity projection. This
calculation does not separate those three effects.

## Can artificial profiles distinguish the three orientations?

[1793991](results/ic1954_mock_1793991/report.txt) used 9be342f1.
At each of the two fixed footprints we constructed H I profiles
for the three angles about the survey centre. The inner geometry
used the H I axis ratio. We injected a flat speed of 120 km/s, a
rising speed of 120 tanh(R/30″) km/s, and the latter plus radial
and tangential streaming of amplitudes 6 and 4 km/s at a phase of
37°. The line dispersion was 8 km/s. We integrated the Gaussian
over 4 km/s channels centred from −180 to +180 km/s, then combined
the profiles with the positive intensity and Gaussian beam weights.
These are artificial spectra at specified positions. We did not
simulate source finding in a full interferometric cube.

At each signal-to-noise setting we generated 64 independent draws
per footprint and geometry with a fixed random seed. The spatial
noise covariance is the normalized overlap of Gaussian beams.
Neighbouring channels share noise through a normalized [1,2,1]
filter. The quoted signal-to-noise ratio uses the median peak of
the unit-area profiles. This model does not account for measured
variations in noise or integrated flux. The extraction searches
all channels for a smoothed maximum and takes a centroid over the
13 channels about it. It never uses the input velocity to centre
the window. Each of the 12 candidate geometries fits both first-
harmonic coefficients, with or without the third harmonic, without amplitude
limits. We select the position angle with the lowest unweighted
rms across the two centres and two axis ratios. Ties and failed
spectra count against recovery. None occurred in these trials.

| Input velocity | Peak S/N | First harmonic correct / 384 | First and third correct / 384 |
|---|---:|---:|---:|
| Flat | 20 | 312 | 141 |
| Flat | 50 | 346 | 139 |
| Rising | 20 | 294 | 146 |
| Rising | 50 | 335 | 148 |
| Rising with streaming | 20 | 278 | 129 |
| Rising with streaming | 50 | 285 | 155 |

Even without noise the windowed first and third fit recovered only
three of six flat cases. Exact full-profile centroids reproduced the
input flat field in a first-harmonic fit. A small error from finite
windows can therefore matter when the model is flexible. In the
streaming case at peak S/N 50, the first fit recovered all 128
global and all 128 inner H I trials. It assigned 99 of 128 infrared
trials to the inner H I direction. Adding the third harmonic reduced
that specific confusion but increased others. These counts concern
orientation recovery among discrete candidates. They do not measure
gravity classification accuracy. No velocity data for IC 1954
were opened. Neither a gravity preference nor an observational
significance follows from these artificial tests.

The [two-panel figure](results/ic1954_fig_1794015/orientation.pdf)
from 1794015 shows the survey-centred brightness axes on the left
and the 512-grid rms at 25 Myr on the right. Each point on the
right represents one centre, rotation sense and axis ratio. The
vertical lines span model choices at a fixed 1 km/s cap per harmonic.
They do not represent statistical confidence intervals.

## Can the angular velocity predictions be distinguished in synthetic spectra?

The previous experiment classified the orientation. Here the
[classifier](tools/ic1954_class.py) has to select the force law or
abstain. The two angular velocity fields use the measured distributions
of stellar light, H I and CO, the common imposed circular speed of
120 km/s and the same 25 Myr perturbation calculation as above. We
use the 256³ calculations to make spectra and the 512³ calculations
to fit them. The code reproduces 60 projected QUMOND minus Newtonian
velocity vectors from [1793983](results/ic1954_sky_1793983/) after
calculating the two responses separately.

A centred spherical halo contributes only to the imposed background.
The Newtonian template therefore describes the angular response to
the baryons. It cannot represent the full range of ΛCDM haloes. The
third input, called the null, has zero angular gravitational response.
The tests use three input geometries at the survey centre, two
rotation senses and two separate sky footprints. Each fit searches
six geometries, both centres and both rotation senses. We subtract
the trial response and fit either the first harmonic alone or the
first and third harmonics on the five radial nodes. For each template
we minimize the rms of the residuals at 45 opposing pairs. Noise
includes the beam and channel correlations described above. The
residuals enter the ranking with equal weight.

An assignment requires a smaller rms than both the competing model
and the null. For each footprint, noise level and harmonic fit we
set the minimum required advantage from the upper 95th percentile
of 768 flat null trials, with a floor of zero. We then generate
fresh independent noise for each test case. Both fits see the same
spectra. Each row covers 1536 mock spectra per input, comprising
128 noise realizations for each combination of footprint, sense and
input geometry. These counts describe a balanced set of scenarios
for one galaxy. They do not estimate population frequencies.

The streaming stress test changes the projected background to
120 tanh(R/30″) km/s and adds radial and azimuthal streaming with
amplitudes 6 and 4 km/s at phase 37°. We superpose these on the
same perturbations computed at fixed circular speed. This tests a
mismatch in the projected kinematics. It is not a dynamical solution
for a rising rotation curve. The null in this case includes streaming.

Two input checks stopped earlier attempts before classification.
In 1794147 the absolute zero mode of one force transform reached
1.065 × 10⁻¹⁴. We recentered the angular force a second time and
kept the 10⁻¹⁴ check. In 1794153 the finite synthetic band changed
the full centroid by up to 1.414 × 10⁻¹⁰ km/s in the failing case.
We extended the band from ±180 to ±256 km/s for every spectrum,
including the nulls, at 4 km/s spacing. Each spectrum must integrate
to unity within 10⁻¹² and match the expected intensity-weighted
velocity to 10⁻¹⁰ km/s before noise. The extraction then uses the
same search and 13-channel window as the orientation tests.

[1794158](results/ic1954_class_1794158/report.txt) gives the
following counts. The two recovery columns count correct assignments
when that model was injected. The last two columns count all assignments
to a gravity model among the nulls and all abstentions among the
3072 spectra that contain a gravity signal. No velocity extraction
failed. See the [full records](results/ic1954_class_1794158/recovery.json)
for both misclassification directions and both sky footprints.

| Background | S/N | Harmonics | Newtonian / 1536 | QUMOND / 1536 | Null errors / 1536 | Abstain / 3072 |
|---|---:|---|---:|---:|---:|---:|
| Flat | 20 | 1 | 438 | 769 | 77 | 1708 |
| Flat | 20 | 1, 3 | 21 | 105 | 88 | 2841 |
| Flat | 50 | 1 | 1199 | 1206 | 59 | 456 |
| Flat | 50 | 1, 3 | 38 | 258 | 93 | 2658 |
| Rising with streaming | 20 | 1 | 448 | 591 | 138 | 1873 |
| Rising with streaming | 20 | 1, 3 | 29 | 94 | 78 | 2860 |
| Rising with streaming | 50 | 1 | 1039 | 872 | 263 | 690 |
| Rising with streaming | 50 | 1, 3 | 34 | 234 | 100 | 2663 |

At S/N 50 the first-harmonic fit misclassified 136 QUMOND injections
as Newtonian on a flat background, rising to 414 with the changed
flow. The reverse errors were 75 and 57. On the latter background
223 nulls were assigned to the Newtonian model and 40 to QUMOND.
Fitting the third harmonic as well removed much of the power to
identify either input. The noise amplitude here scales with the
median spectrum peak in each input case.

### Vary the radial profile and streaming separately

[1794175](results/ic1954_factor_1794175/report.txt) used a new seed.
We fixed the noise scale to the median peak of the flat null spectra
at each orientation, rotation sense and footprint. We used the same
noise realization for four different backgrounds at fixed input model.
The [figure](results/ic1954_factor_1794175/classification.pdf) shows
the fraction recovered for each model and the fraction of nulls
assigned to either model at S/N 50. The table gives counts for
the first harmonic fit. Each column uses 1536 trials per row.

| Profile | Streaming | Newtonian recovered | QUMOND recovered | QUMOND called Newtonian | Null errors |
|---|---|---:|---:|---:|---:|
| Flat | No | 1178 | 1185 | 105 | 57 |
| Rising | No | 1119 | 1144 | 113 | 106 |
| Flat | Yes | 1118 | 897 | 404 | 169 |
| Rising | Yes | 1020 | 862 | 386 | 236 |

At fixed flat rotation speed, streaming alone caused 141 new null
errors and removed 29. Changing only the radial profile caused 77
new errors and removed 28. Changing both caused 207 new errors and
removed 28. The joint case also shows strong geometry dependence.
The null error counts out of 512 were 11 for the global H I angle,
143 for the inner H I angle and 82 for the infrared angle. Adding
a third harmonic reduced the joint null count to 69 of 1536, but
the fit abstained on 1386 Newtonian and 1273 QUMOND inputs.
[Transition tables](results/ic1954_factor_1794175/factor.json)
give paired changes for all classes. They include every failure.

### Calibrate on both types of wrong assignment

The [next test](tools/ic1954_robust.py) uses new noise at nominal
S/N 50. We set the score to zero for correct decisions, abstentions
and failed extractions. Otherwise it equals the positive margin of
the wrong model against its nearest competitor. This includes either
assignment to a null. We calibrate each footprint and harmonic fit
separately. We simulate 256 spectra per combination of geometry,
sense, background and input class. The threshold is the largest
245th smallest score across the 72 combinations. The test demands
strict exceedance. For a fresh exchangeable trial within one such
combination, the probability of exceeding its own order statistic
is at most 12/257, averaged over calibration and test noise.
This marginal rank bound does not constrain new physical scenarios
or guarantee an empirical rate below 5% in every finite test set.

The test uses independent noise across input models and scenarios.
It repeats the four calibration scenarios and adds streaming at
82° and 127° with each radial profile. These phases respectively
shift the twofold velocity pattern by a quarter cycle and reverse
its sign relative to 37°. The phases were fixed before this job.
All scenarios share the same mass maps and force templates.

[1794183](results/ic1954_robust_1794183/report.txt) gave first
harmonic thresholds of 0.05052 and 0.04970 km/s for the H I and
infrared footprints. With the third harmonic they were 0.01138 and
0.01016 km/s. The table pools only the two new phases, both radial
profiles and the two footprints. Each row represents 6144 simulated
spectra. The same spectra enter both fits.

| Harmonics | Input | Assigned Newtonian | Assigned QUMOND | Abstained | Failed |
|---|---|---:|---:|---:|---:|
| 1 | Newtonian | 1856 | 19 | 4269 | 0 |
| 1 | QUMOND | 9 | 2442 | 3693 | 0 |
| 1 | Null | 7 | 0 | 6137 | 0 |
| 1, 3 | Newtonian | 61 | 56 | 6027 | 0 |
| 1, 3 | QUMOND | 49 | 200 | 5895 | 0 |
| 1, 3 | Null | 35 | 25 | 6084 | 0 |

With the first harmonic, the test recovered 4298 of 12,288 injected
models, chose the wrong one in 28 and abstained in 7962. The small
pooled error count hides sensitivity to individual conditions. At
127° on a rising profile, one combination of footprint, geometry
and rotation sense yielded nine incorrect QUMOND assignments in
128 Newtonian trials. With both harmonics the test abstained on
11,922 of the 12,288 injections. The [full results](results/ic1954_robust_1794183/robust.json)
give the per-combination calibration and test counts.

The simulated sky orientations, artificial flow phases and noise
levels are sensitivity tests. No observed IC 1954 velocities entered
these calculations. An observing programme would need independent
constraints on the disc orientation and noncircular motions, realistic
line profiles and a halo population before using a classification
as a test of gravity. These results do not justify opening the
validation velocity data or selecting a preferred orientation from
the model contrast.

## Which independent observations would improve the test?

[1794196](results/ic1954_flow_1794196/report.txt) tested external
constraints on the **same** spectra. The [experiment](tools/ic1954_flow.py)
holds the mass maps and the force calculation fixed. Each fit uses
a separate threshold from the same calibration trials and the same
order statistic as in 1794183. Both the threshold and the residuals
can change when we supply more information.

The test uses a rising circular profile, S/N 50 and a twofold streaming
pattern with phase 7° or 67° at 72 arcsec. In one set the phase stays
constant. In the other it changes by +45° or −45° from 40 to 104 arcsec.
It stays fixed outside that interval. This changes the direction of
the noncircular motions in the model plane. It leaves the disc plane
unchanged. All streaming amplitudes are the same as before.

* The reference fit searches all 24 combinations of centre,
  orientation and rotation sense. It fits the first harmonic.
* With known geometry we fix the true centre, position angle and
  axis ratio. The two senses remain possible unless specified.
* One fit allows a single additional third harmonic shared across
  all five radii. For the imposed constant phase α the projected
  streaming is proportional to 5 cos(φ − 2α) − cos(3φ − 2α).
  The code checks that the common third harmonic and the fitted
  first harmonics remove this velocity pattern after beam averaging.
  A phase gradient breaks that identity.
* With an external velocity map we subtract only the intensity-weighted
  projection of the streaming term from each extracted centroid. We
  leave the circular profile and gravitational perturbations in place.
  Here the external map is exact. Even with this ideal information
  a finite window can bias an extracted centroid.

The table covers the cases with a radial phase gradient. Each row
uses the same 12,288 gravity injections and 6144 nulls. All extractions
succeeded. For the [paired counts](results/ic1954_flow_1794196/comparison.json)
the rows of each transition matrix give the reference decisions.
The columns give the alternative decisions.

| Information or fit | Correct | Opposite model | Abstain | False assignment on null |
|---|---:|---:|---:|---:|
| Reference | 4187 | 48 | 8053 | 17 |
| Geometry | 4051 | 42 | 8195 | 10 |
| Geometry and sense | 4071 | 42 | 8175 | 1 |
| Shared third harmonic | 3930 | 157 | 8201 | 106 |
| Shared third harmonic and geometry | 5204 | 310 | 6774 | 88 |
| Streaming map | 6181 | 66 | 6041 | 56 |
| Streaming map and geometry | 7418 | 107 | 4763 | 45 |
| Streaming map, geometry and sense | 7638 | 131 | 4519 | 12 |

With the external map and geometry, 3251 previously missed models
were recovered and 20 previous successes were lost. The gain comes
with additional wrong assignments. Geometry alone lowered the number
of false assignments on nulls but did not raise the recovery count.
For constant phase the same three recovery counts were 2046
(reference), 1974 (geometry) and 3735 (map and geometry) out of 6144.
Fitting a single third harmonic with known geometry led to 74 wrong
assignments out of 6144 at constant phase and 310 out of 12,288
with a phase gradient. In one trial group with a gradient the fit
assigned 34 of 128 QUMOND injections to the Newtonian model.

### Sensitivity to a biased external map

[1794203](results/ic1954_bias_1794203/report.txt) replayed the
exact-map calculation with and without known geometry. It reproduced
all 432 sets of counts with the original thresholds. The code also
checks the rotation of the twofold flow against direct evaluation at
three phase offsets. We offset the phase at every radius by the
same angle or multiply both velocity amplitudes by the same factor.
Each sign uses the same noise and model inputs. The signs are
sensitivity limits and do not double the sample size.

Two rules show the consequence of a biased correction. The first
uses the thresholds for an exact map. The second calibrates again
at the specified error magnitude and takes the larger threshold
over the two possible signs within each footprint. Neither rule
uses the test phases to set a threshold. The second rule presumes
that we know the magnitude of the error. It gives no guarantee for
an unknown mixture of errors.

The [figure](results/ic1954_bias_plot_1794216/bias.pdf) uses known
geometry and both rotation senses. The denominator includes all
18,432 gravity injections per point across both fixed and varying
phases, including abstentions. The top row gives the percentage
assigned to the correct model. The bottom row gives the percentage
assigned to the opposite model. The remainder abstained. Separate
nulls and the highest error counts among groups of 128 trials
appear in the [tables](results/ic1954_bias_plot_1794216/summary.json).

| Assumed correction error | Correct with new threshold | Wrong with new threshold | Wrong with exact-map threshold | Null errors with new threshold / 9216 |
|---|---:|---:|---:|---:|
| None | 11,153 | 152 | 152 | 63 |
| Phase ±5° | 10,626–10,703 | 129–136 | 171–185 | 59–76 |
| Phase ±10° | 9426–9556 | 98–102 | 241–260 | 34–53 |
| Phase ±20° | 7178–7249 | 45–50 | 507–526 | 16–22 |
| Amplitude ±25% | 10,164–10,597 | 129–144 | 190–226 | 22–51 |
| Amplitude ±50% | 8736–9111 | 131–149 | 295–378 | 15–28 |

With a −20° error the exact-map threshold produced up to 47 wrong
decisions among 128 trials in a single group. These were QUMOND
inputs assigned to the Newtonian template with the inner H I
geometry, the H I footprint and a constant phase of 7°. Allowing
for the error reduced the maximum across groups to 10. Even with recalibration the
maximum reached 21 of 128 with a −50% amplitude error. Across the
tested phases, a 10° bias still allowed recovery of just over half
the injected models in this ideal geometry experiment. At 20° the
recovery rate fell below 40%. These figures describe the imposed
flow, sky sampling and simulated noise. They cannot set a universal
observational tolerance.

This comparison motivates independent constraints on noncircular
motion and tests of their uncertainties before interpreting a
rotation curve. The assumed streaming map is synthetic and supplies
information about the actual flow in sky coordinates. It can encode
orientation even in fits that search over geometry. We do not have
such a map from independent observations here. No measured
velocities were accessed.
