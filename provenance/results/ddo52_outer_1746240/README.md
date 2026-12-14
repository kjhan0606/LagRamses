# Circular velocities along the DDO 52 major axis

The [compiled forces](products/forces.npz) give the inward accelerations
at azimuths 0 and π on the 36, 72 and 108 arcsec rings. The 256³
periodic grid spans 64 kpc. We use the two actual axial samples per ring
rather than the sector medians. The [map geometry](../ddo52_disc_map_20261203/sources.json)
sets the distance to 10.3 Mpc and inclination to 55.1 degrees.
We assign positive projected velocity to the positive axis by convention.
Reversing the assignment reverses every offset and preserves the error.

Let b and q denote the baryon and QUMOND inward accelerations.
Write S = √q₊ + √q₋ and T = (b₊ − b₋)/S. The circular speeds divided
by √R for a halo matching the projected velocity separation are
(S ± T)/2. Squaring and subtracting b gives a common halo acceleration h.
The QUMOND velocity minus the halo prediction then has the same value
d on both sides. Raising h moves the two signed residuals in opposite
directions, as does lowering h. For any adopted systemic shift v, one
absolute residual must therefore reach at least |d − v|. Choosing the
midrange of d minimises the maximum over rings. The half range is a
lower bound. The matching halo attains the bound for both maps because
h is positive and R²h increases outwards.

| Map | d at 36″ | d at 72″ | d at 108″ | Best common shift | Minimum maximum error |
| --- | ---: | ---: | ---: | ---: | ---: |
| Natural | 0.3544 | −2.6019 | 1.6908 | −0.4555 | 2.1463 |
| Robust | 0.1911 | −3.0592 | 1.5035 | −0.7779 | 2.2814 |

All velocities are in km/s. The matching halo accelerations in units
of 10⁻¹² m s⁻² are (13.0392, 13.5575, 15.6542) and
(13.0805, 13.9527, 16.4703) respectively. The velocity optimum
differs from the acceleration optimum for sector medians.

The [analysis](../../tools/ddo52_vector_grid.py) records axis_fit.csv
for the planned mesh comparison. The [tests](../../tools/test_ddo52_vector_grid.py)
reconstruct all six velocities from the matching profiles and check
the extrema against the archived forces. The two largest residuals
of opposite sign come from the middle and outer rings. The outer
line width remains poorly constrained. Neither the published errors
on ring speeds nor the two reductions provide independent uncertainties
for six axial velocities. Pressure, streaming, beam convolution and
halo asymmetry can change the result. No observational preference follows.

## Beam test for the six axial velocities

The [Grammar job](../../tools/ddo52_axis_beam.sbatch) uses three archived
inputs. The [analysis](../../tools/ddo52_axis_beam.py) reads the compiled
forces, disc geometry and the 11.76084 by 7.14528 arcsec restoring beam
at position angle 72.92 degrees. Both mass maps use the same beam.
The tracer brightness is proportional to (1 + A cos φ)/(1.2 + exp(R/77″))
for A = 0 and ±0.2. The polar quadrature includes the area factor R.
The trial dipoles change only the light weights. The trial tracer is
independent of the gas used for gravity. Masking, pressure, channel
sampling and streaming remain outside the cold centroid test.

We interpolate inward accelerations on the archived polar grid and
sample the disc at 1, 2, 4 and 8 times the original density per axis.
The sweep checks integration and sampling of the halo profile at fixed
force resolution. The code rejects circular motion at nonpositive QUMOND
acceleration within the beam. A Gaussian truncated at five standard
deviations mixes signed line-of-sight speeds with weights proportional
to tracer flux. At each distinct sampled radius the halo adds one mass
shared by every azimuth. A constant inward halo acceleration and a
17 km/s offset supply a control with a known exact fit.

Use the interval for the ordered halo fit. A positive lower endpoint
excludes exact matching for the sampled model within numerical accuracy.
An interval spanning zero remains inconclusive unless a feasible fit
reaches the desired precision. Compare both endpoints across samplings.
The interval for the extra cost of shell ordering answers a different
question. The [synthetic tests](../../tools/test_ddo52_axis_beam.py)
include asymmetric light, an unresolved kernel recovering the analytic
lower bound, and invalid support. Actual beam results require a job.

## Shared radial pressure support before spatial averaging

For each radius subtract the same nonnegative squared drift speed
from both squared circular speeds in each model. The QUMOND speed sum
falls from S to S' in physical velocity units. The squared speed
difference stays fixed in each model. Matching the projected separation
therefore changes the required systemic shift from d to d S/S'.
The two extreme cold shifts have opposite signs. Their separation
cannot decrease while the streaming speeds remain positive and the
matching profiles remain admissible.

The [pressure inputs](../ddo52_hi_refit_1746289/products/comparison.csv)
supply three alternative radial corrections for both maps. All entries
are in km/s. The last columns give the minimum maximum error over
six signed velocities. Drift speeds below are rounded for display.

| Input | 36″ | 72″ | 108″ | Natural | Robust |
| --- | ---: | ---: | ---: | ---: | ---: |
| Cold | 0 | 0 | 0 | 2.1463 | 2.2814 |
| Published | 0.22 | 2.26 | 11.20 | 2.1666 | 2.2989 |
| Fixed-angle refit | 1.6853 | 3.4108 | 5.3175 | 2.1547 | 2.2897 |
| Refit prescription on published inputs | 4.1216 | 6.3619 | 8.3062 | 2.1716 | 2.3072 |

The [archived regression](../../tools/test_ddo52_vector_grid.py)
checks the original acceleration pairs, pressure table, halo mass
ordering, signed velocity residuals and speed-sum ratio. The calculation
uses the [pressure prescription](../../tools/ddo52_hi_refit.py)
only through the tabulated drift speeds. The alternatives share data
and do not give a confidence interval. Unequal pressure corrections
between models at opposite positions can change the squared speed
difference. The result does not extend to beam-averaged centroids.

## An axial degeneracy and an off-axis check

For the point samples, allow a continuous two-dimensional perturbation
in the halo model. On each selected ring set the tangential perturbation
to A cos θ, with A equal to the required shift minus the fitted common
zero point, divided by sin i. The projected shifts on the two ends of
the major axis are equal. The [flow function](../../tools/ddo52_vector_grid.py)
extends the perturbation to nonoverlapping annuli with half-width 18″.
For a uniform sheet the added flow has zero divergence. The calculation
does not solve the momentum equation or impose steady flow on the H I map.

| Map | A at 36″ | A at 72″ | A at 108″ |
| --- | ---: | ---: | ---: |
| Natural | 0.9876 | −2.6170 | 2.6170 |
| Robust | 1.1814 | −2.7816 | 2.7816 |

Amplitudes are in km/s. For a radial coordinate x in half-width units
relative to a ring, the tangential factor (1−x²)²(1−7x²) ranges from
−32/49 to 1. The absolute radial factor is at most one since the local
radius exceeds the half-width. The peak in-plane speed equals max |A|.
The projection bound requires at least the cold optimum divided by sin i
for an exact match with one perturbed model. The construction attains
the bound for six unblurred point velocities.

Any odd azimuthal harmonic in either polar velocity component changes
sign across a diameter. The projection factors also change sign.
Subtracting opposite velocities cancels the perturbation and the
systemic velocity. Matching the velocity separation therefore still
requires the same h derived above for each diameter away from the minor
axis. The inverted accelerations at 45° and 225° (indices 8 and 40)
are (11.2544, 11.4440, 14.8484) for natural and (11.1215, 11.5027,
15.0990) for robust in units of 10⁻¹² m s⁻². All six fall below the
corresponding axial values. A common spherical halo plus odd modes
alone cannot match both diameters. The extra direction was examined
after calibration. Finite beams, unequal weights, even modes and
nonaxisymmetric haloes require separate tests. The [regressions](../../tools/test_ddo52_vector_grid.py)
check continuity, numerical divergence, velocities and archived forces.

## Eight point velocities and a signed radial bend

The two diameters alone admit an exact kinematic fit with free phases
of the first and second tangential harmonics. The projected four-column
design has full rank at 0, 45, 180 and 225 degrees. No bound on the
amplitudes or dynamical consistency is imposed.

Instead average eight signed velocities with alternating signs starting
positive on the major axis at zero degrees. Projection of in-plane
harmonics through order two yields angular orders zero through three.
All cancel. This discrete fourth harmonic also responds to higher
aliased orders. Compute the same average for circular velocities from
the [archived fields](products/forces.npz), using indices 0,8,...,56.
In each antipodal contribution the difference of square roots shrinks
towards zero as a common halo acceleration increases. Summing the
individual intervals encloses every halo, even without mass ordering.

| Map | Angle | QUMOND | Halo minimum bound | Halo maximum bound |
| --- | ---: | ---: | ---: | ---: |
| Natural | 36″ | 0.08517 | −0.00927 | 0.04360 |
| Natural | 72″ | −1.01720 | −0.53644 | 0 |
| Natural | 108″ | 0.72536 | 0 | 0.37118 |
| Robust | 36″ | 0.18740 | −0.00843 | 0.08749 |
| Robust | 72″ | −1.50865 | −0.81170 | 0 |
| Robust | 108″ | 0.67969 | −0.01346 | 0.35338 |

All velocities are in km/s. The middle value minus the log-radius
interpolation of the endpoints has QUMOND minus halo upper bounds
of −0.719560 and −0.939704 km/s. The endpoint weights are positive
in the interpolation, so both endpoint gaps reinforce the middle gap.
The [analysis](../../tools/ddo52_vector_grid.py) saves the signed bend
interval with each row of the corresponding mesh and map. The
[tests](../../tools/test_ddo52_vector_grid.py) check projection,
third-order leakage, halo enclosure and both archived bounds.
The calculation uses unblurred points at fixed geometry on one mesh.
The six-aperture beam experiment does not test the eight-point statistic.

## Beam transfer for the four-diameter test

The [Grammar runner](../../tools/ddo52_octant_beam.sbatch) samples all
eight positions per ring. The [analysis](../../tools/ddo52_octant_beam.py)
uses the same restoring beam and trial brightness patterns as the
six-aperture calculation. The innermost minor-axis aperture approaches
the inner edge of the polar force grid. We truncate the Gaussian at
3 and 3.5 standard deviations to avoid extrapolation. The two maps,
three brightness patterns, four integration densities and two truncations
give 48 cases. We record failed circular solutions explicitly.

Each of 24 beam rows integrates signed velocity with unit total flux
weight. Apply the alternating angular weights and the signed radial
interpolation residual to the rows to get one response per tracer.
The output retains all centroids for QUMOND and the nominal NFW halo.
A negative gap means a lower QUMOND bend.

For symmetric light the combined response has equal weights at opposite
positions. The projected circular velocities carry opposite signs.
At each sampled radius the smallest allowed halo acceleration is the
larger of zero and the magnitude of the most negative illuminated
baryonic acceleration. Each weighted difference of square roots then
approaches zero monotonically as halo acceleration increases. Summing
the signed intervals bounds the halo bend. An interval spanning zero
for the QUMOND minus halo gap is inconclusive. Unequal light can break
the cancellation. For nonzero dipoles we report only the nominal NFW
comparison.

For each angular order m the four coefficients multiply cosine and
sine in the tangential velocity and cosine and sine in the radial
velocity. Project each basis function and contract with the combined
response separately at every radius. Summing the Euclidean norms of
the resulting four-vectors gives leakage_per_kms in order m = 1, 2, 3.
The value bounds the absolute bend change for a coefficient norm of
at most 1 km/s at every radius in one model. Independent phases between
radii permit the bound to be attained on the discrete grid. The norm
does not specify the physical amplitude distribution of the gas flow.

The [synthetic tests](../../tools/test_ddo52_octant_beam.py) check the
point limit, common spherical accelerations, symmetry breaking, and
attainment of the leakage bound. The tests do not establish gravity
resolution convergence or measure actual DDO 52 gas velocities.

## Coherent streaming across all 24 beam centroids

The [streaming diagnostic](../../tools/ddo52_octant_flow.py) fits the
QUMOND minus nominal NFW centroid vector before reducing the data
to a single bend. Add the fitted flow to the halo prediction. For each
angular order use tangential cosine, tangential sine, radial cosine
and radial sine coefficients, in that order. Interpolate each coefficient
linearly in radius between 36, 72 and 108 arcsec and hold the endpoint
values outside. Project into the sightline and apply the exact same
normalized beam rows as for the two circular fields.

Fit a free systemic offset in every case. The fixed calculation retains
the nominal rotation curve. A separate sensitivity test also fits a
signed axisymmetric tangential correction with the same three knots.
The latter test can absorb differences in mean rotation and need not
correspond to any physical halo. Compare orders 1 through 2 with
orders 1 through 3 under both assumptions.

After projecting out the nuisance columns, retain singular values
above 1e-10 times the larger of unity and the largest singular value.
Minimize the unweighted sum of squared residuals in the retained
subspace. Among equivalent fits choose the smallest coefficient norm.
At each knot, azimuthal mean square in-plane speed equals half the
sum of squared Fourier coefficients. The joint RMS averages those
three mean squares with equal weights before taking the square root.
Neither the systemic offset nor the optional rotation correction
enters the norm. Inspect the residual bend, all 24 residuals and the
singular spectrum alongside the RMS. A small remaining bend can hide
a poor fit elsewhere. A small residual obtained with a large velocity
does not establish a plausible dynamical degeneracy.

The [tests](../../tools/test_ddo52_octant_flow.py) recover an exact
third-order imitation of a fourth angular harmonic at point apertures,
check the beam projection and radial interpolation, and isolate a
mean rotation offset. No measured velocities, noise covariance,
continuity equation or pressure constraint enter the fit. Results
from the earlier six-aperture job do not measure this effect.

## A rotating m = 3 density pattern

Astra recommended restricting the velocity fit with tracer continuity
before inspecting independent galaxy velocities. The optional Grammar
command `ddo52_octant_beam.sbatch FULL_REVISION --continuity` uses
the archived natural and robust gas maps as alternative tracer weights.
The two reductions share one galaxy and cannot count as independent
detections. Each reduction has a separate fit. Four integration grids
and two kernel cuts give 16 cases. No observed velocities enter.
The maps already include instrumental smoothing and masking. Using
the maps as brightness templates under the same additional kernel
tests sensitivity to structure without recovering intrinsic emission.

The [calculation](../../tools/ddo52_continuity.py) takes the real
part of each complex amplitude times exp(3i theta). Let S denote the
mean surface density and A the fractional third harmonic, twice the
mean of surface density times exp(−3i theta) divided by S. Let V
and T be the mean and third harmonic of the nominal halo plus baryon
circular speed. In a pattern rotating at a single speed Omega, the
linearized source-free continuity equation requires

    F = R S u
    F' + 3 i S [T + v + (V − R Omega) A] = 0

for radial and tangential velocity corrections u and v. The radial
flux F is quadratic through three complex values at 36, 72 and 108
arcsec, including continuation into the beam margins. Radii in the
equations use kpc. S is normalized by the mean density across the
three knots. The factor for helium cancels. Continuity fixes v given
F and Omega. The linearization discards products of perturbations.

Minimize the RMS correction speed averaged over azimuth and equally
over the three knots subject to matching the single signed cold QUMOND
bend. Whitening the speed norm by singular value decomposition reduces
the constraint to an orthogonal projection onto a hyperplane. The
pattern speed can have either sign. Check the fitted speed, peak
fractional density mode, peak RMS relative to circular speed and all
24 remaining centroid residuals after subtracting one systemic velocity.
Matching one bend need not match the velocity field. Large perturbations
invalidate a linear interpretation. The QUMOND target remains circular.
The calculation imposes no Euler equation, pressure model or independent
prior on pattern speed. A physical discrimination claim requires an
independent range for gas motions and a consistent treatment of both
models. The [synthetic tests](../../tools/test_ddo52_continuity.py)
check flux conservation, the constrained minimum, map orientation
and the projected bend.

### Applying continuity to both gravity laws

The paired output uses the same surface density, pattern speed and
normalized beams in both models. Each model has independent complex
radial fluxes at the three knots. Write delta for QUMOND minus nominal
NFW. Subtracting the two linearized continuity equations gives

    delta(T + v) = i delta(F') / (3 S) − delta(V) A .

The shared pattern speed cancels before projection. A pure change
in the circular third harmonic T can disappear entirely from the
corrected velocity difference at equal radial flux. A change in mean
rotation V leaves a third harmonic through the tracer asymmetry A.
No cancellation argument requires an axisymmetric beam. Independent
patterns or different tracer maps would invalidate the subtraction.

The paired bend fit minimizes the mean of the two squared knot RMS
speeds subject to one common bend. The objective separates into the
squared norms of the mean and half-difference of the corrections.
The mean fit determines the least costly common pattern speed, which
the centroid difference alone cannot measure. The half-difference
fit enforces the bend. Report both individual speeds because the
minimum joint RMS need not minimize the larger individual speed.

Two further fits drop the bend constraint. One minimizes the RMS
difference of all 24 centroids and the other minimizes the RMS of
12 antipodal averages. Each removes a common velocity offset and fits
six real radial flux differences. Each uses a relative singular value
cut of 1e-10. The averages reject pure odd angular orders at point
apertures. Asymmetric light can mix odd and even signals under beam
averaging. Neither residual has an observational significance without
a covariance and an independent physical constraint on the flow.
The [tests](../../tools/test_ddo52_continuity.py) check exchange of
gravity laws, a shared solid-body rotation, an exactly degenerate
third harmonic and the even response to a change in mean rotation.

### Dependence on the radial flux profile

The paired_hermite comparison replaces the quadratic flux by a cubic
Hermite interpolant. Each complex flux and radial derivative can vary
independently at all three knots. The end polynomials continue across
the beam margins, preserving every quadratic profile and derivative.
The two models still share one pattern speed. A change in pattern speed
can be offset by changes in the common flux derivatives at the knots.
The output therefore gives a null pattern speed and uses zero as the
representative value for the individual flux arrays. Entries are the
three fluxes and three derivatives for the real part followed by the
same sequence for the imaginary part. The peak half-difference RMS
across sampled beam radii is independent of the common pattern speed.
It can exceed the RMS at the knots. No penalty restricts radial
curvature between the knots.

At positive radius and surface density, a freely chosen flux and
derivative independently specify radial and tangential third harmonics
under linear continuity. At each point ring the sky projection maps
those harmonics onto angular orders two and four. For example, adding
c cos(3 theta) to the tangential speed and −c sin(3 theta) to the
radial speed gives c sin(i) cos(4 theta) in projection. Reversing the
radial sign gives c sin(i) cos(2 theta). A phase change supplies the
sine of twice the azimuth. The sine of four times the azimuth vanishes
at all eight points. For nonzero inclination the three remaining
patterns span all zero-mean antipodal averages on a ring. The three
rings therefore admit nine independent changes. A quadratic complex
flux has only six real differences between models.

Consequently a residual with quadratic flux can follow from the radial
restriction alone. For identical circular fields and an imposed bend
offset B, the minimum joint RMS for point samples is

    |B| / (2 sqrt(3) sin(i) ||w||_2)

where w contains the three radial bend weights. Equal and opposite
fourth-harmonic projections with amplitudes proportional to w attain
the Cauchy–Schwarz bound. The synthetic tests verify the bound and
the nine-dimensional response. The formula excludes pre-existing
differences in circular fields and finite beams. The beam calculation
fits the projected design directly. Even an exact kinematic fit
requires an independent check of amplitudes and gas dynamics.

### Minimum differential streaming for the archived point predictions

For the unblurred 256 cubed field with no centre subtraction, allow
a third harmonic in each in-plane velocity component. The speed norm
refers to the difference between the flows of the two models, with
equal angular and ring weights. A tangential contribution c cos(3 theta)
and radial contribution −c sin(3 theta) produce c sin(i) cos(4 theta).
The speed norm on the ring is |c|. No smaller third-harmonic RMS
can produce the same alternating signal because the projected fourth
cosine coefficient is half the difference of the tangential cosine
and radial sine coefficients times sin(i).

Let d be the vector of distances from each QUMOND F to the corresponding
halo interval. Matching all three values requires at least
||d|| / (sqrt(3) sin(i)). Matching the bend alone instead requires
the distance of the signed bend interval from zero divided by
sqrt(3) sin(i) ||w||. For the upper bounds set the halo to zero.
All sampled baryonic accelerations are positive. Each halo interval
sums the negative and positive antipodal terms separately, so adding
both endpoints recovers the zero-halo F. Use the three resulting
signed gaps directly for the ring fit. For the bend fit project the
gap vector onto w first.

| H I map | Bend only | All three alternating values |
| --- | ---: | ---: |
| Natural | 0.4089–0.4109 | 0.4214–0.4219 |
| Robust | 0.5341–0.5406 | 0.5463–0.5511 |

Entries are approximate brackets in km/s on the minimum over
nonnegative spherical accelerations and unrestricted third-harmonic
coefficients. The [archived-field regression](../../tools/test_ddo52_vector_grid.py)
checks all three alternating velocities directly after adding the
constructed flow. The zero-halo witness need not match the mean speed,
the individual centroids or any independent dark matter constraint.
The bracket is kinematic and uses no continuity or pressure prior.
It does not give the measured noncircular speed or a fit to a
cosmological halo. For the equal joint RMS of two freely adjustable
flows the minimum is half the differential cost.

### Comparing three beam amplitudes under paired continuity

The continuity run also reports two fits under each radial flux basis.
At every radius average the four opposing aperture pairs and remove
their ring mean. The alternating fit retains the signed fourth cosine
coefficient at each of the three rings. The even_shape fit retains all
four centered pair averages at each radius, with nine independent
components in total. Independent ring offsets are discarded by design.
The existing antipodal_fit removes one global offset and therefore
tests a different constraint.

First minimize the unweighted velocity residual using a relative
singular value cutoff of 1e-10. Among the resulting solutions minimize
the norm of the half-difference velocity at the three knots by varying
the null-space coefficients. The common flux and pattern speed retain
the independent minimum of the mean flow. Report twice the half-difference
norm as differential_knot_rms_kms and the quadrature sum of the mean
and half-difference norms as joint_knot_rms_kms. A nonzero residual
means the reported speed only attains the best approximation. The
peak differential RMS samples the same solution at all radial grid
points touching an aperture. The peak itself has not been minimized.

For point samples a constant alternating amplitude A has zero radial
bend. Matching all three amplitudes with Hermite fluxes still requires
a differential RMS of |A| / sin(i) for identical circular fields.
Adding a projected second cosine of the same amplitude increases the
full shape cost by a factor of sqrt(2). Synthetic regression tests
cover both cases. Neither the fit nor the unweighted residual provides
an observational likelihood. The finite-beam run uses a fixed halo
and cannot inherit the point-sample bound over all spherical halos.
