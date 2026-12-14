# NGC 1744 H I annular coverage

Grammar job 1737671 completed in 13 seconds with exit code 0:0. The run retained only source label 1 and used the fixed orientation centred at 04h59m58.84s, −26°01′34.0″ with inclination 62°, position angle 162°, and distance 9.3 Mpc. Both maps use the same 40 annuli of width 16 arcsec. The checksums verify the input manifest and both output tables. The run used no velocities and created no snapshots. [Slurm accounting](slurm_accounting.txt) · [Input and beam records](../ngc1744_public_inputs/README.md)

| Map | Detected H I mass (solar masses) | Centre of last annulus with at least 50% mask coverage (kpc) |
| --- | ---: | ---: |
| r00_t00 (fine) | 3.428 × 10⁹ | 19.84 |
| r10_t00 (coarse) | 3.439 × 10⁹ | 22.72 |

The detected gas masses exclude helium and differ by 0.31% relative to the fine map. Neither map places detectable flux from the target label outside the 640-arcsec analysis edge. Each map covers at least 97.8% of the projected annular area at the five centres spanning 3.25 to 6.13 kpc. The area estimate uses pixel centres and can slightly exceed unity. At those same centres the annular H I surface density spans 4.94–5.31 solar masses per square parsec in the fine map and 4.87–5.17 in the coarse map. The measured footprint includes the radial span needed for the earlier bar and beam check. The mask coverage does not measure rotation-curve precision, azimuthal streaming, or covariance. The analysis sets no primary radii. [Annular table](measured/annuli.csv) · [Full-map sums and geometry](measured/summary.json)

## Conditional single-observation forecast

The [forecast](../../tools/ngc1744_separation.py) uses model fields and
the H I flux mask only. For each direction w retained in transfer.json,
apply exactly those weights to the signed LOS sums on the listed triplets.
The QUMOND lower endpoint is the minimum projected QUMOND prediction
over pressure and radial flow choices minus the allowed first-harmonic
shift. The control upper endpoint is its maximum plus its own shift.
Each shift equals the assumed amplitude times the sum of the two-component
response norms over bands and velocity components. The baseline assumes
zero first-harmonic amplitude. Reoptimized directions assume 1, 3 or 5 km/s.

For disjoint ordered endpoints, a score above their midpoint selects
QUMOND, a score below selects the specified control and a tie abstains.
Zero directions and overlapping endpoints give no decision. For separation
D between the endpoints, the worst conditional Gaussian tail probability
is bounded by Phi(−D/(2 s h)), where s is the pixel velocity standard
deviation and h is the larger projected standard deviation at unit noise
over the independent and beam covariance models. Both use the same w.
The reported ceiling on s is D/(2 h Phi⁻¹(0.95)). The 5 per cent target
is a design choice for each true model conditional on these assumptions.

These are alternative sensitivity forecasts. Select and freeze a direction,
control, morphology, nuisance grid and noise assumptions before evaluating
any observed velocities. The bound excludes data-dependent selection,
flux and geometry errors, and flows outside the specified family. It gives
no joint guarantee across multiple contrasts. A fixed spherical NFW halo
does not represent the full range of hydrodynamic Lambda CDM predictions.
The local acceleration law is a diagnostic of the field response.

## Moving the sampling apertures

The [sampling test](../../tools/ngc1744_sampling.py) keeps the nominal
triplets, weights and decision boundary. Move the centre by ±1 arcsec
along either projected sky axis or vary the adopted position angle or
inclination by ±1 degree, one at a time. These are sensitivity steps.
They have no assigned probability. The sky, beam, tracer flux and model
velocity fields stay fixed. Only the sightlines used for extraction move.
This does not propagate uncertain deprojection through the mass map or
the gravity solver.

For each setting recompute the beam weights, both noise covariances,
the first-harmonic response and all model scores. Use the smaller distance
from the original threshold to the new worst-case endpoints in place of
D/2. A common shift can cross that threshold even when D stays fixed.
Missing support or a crossed threshold in any case leaves the combined
noise ceiling undefined. Otherwise save the smallest ceiling over the
nominal case and eight alternatives. This tests nine extractions of one
galaxy. It gives no independent replication or bound for simultaneous
offsets. The [synthetic tests](../../tools/test_ngc1744_sampling.py)
include a shifted midpoint, missing support and surviving curvature.

## Rotation sign and the fixed decision

The [sampling forecast](../../tools/ngc1744_sampling.py) now reports
`joint_max_pixel_sd_kms_for_5pct_error` for each eligible fixed decision.
Use the unweighted mean of positive-side minus opposite-side LOS velocities
over all complete rings to orient the observed field. Each complete ring
contributes eleven pairs. Fix completeness from the flux mask alone.
Missing model velocities in a contributing beam preclude a forecast.
Reversing the global orientation reverses both the difference and the
signed curvature. A constant systemic velocity cancels from the difference.

For each aperture setting take the smallest expected orientation difference
across both hypotheses and all pressure and radial-flow scenarios. Subtract
the worst first-harmonic loss for a single hypothesis, using the sum of
the norms of the projected cosine and sine coefficient pairs times A.
A nonpositive remainder gives no guaranteed sign. Project each of the
two aperture noise covariances onto the same difference and retain the
larger standard deviation at unit pixel noise.

An incorrect final classification requires an incorrect sign or a failure
of the fixed decision evaluated with the true sign. Bound their union by
allocating 0.025 to each one-sided Gaussian tail. Divide each positive
margin by its unit-noise standard deviation and the 0.975 normal quantile.
Use the smaller ceiling, then the minimum across the nine possible
extractions. This conservative allocation needs no independence between
the sign and curvature errors. The previous ceiling assumes a known sign.
The nine cases describe alternative fixed geometries. Selecting the most
favourable extraction or statistic using velocities would invalidate the
bound. The forecast assumes fixed flux and Gaussian velocity errors.
Mock calibration of the observational pipeline remains necessary.

The [synthetic tests](../../tools/test_ngc1744_sampling.py) include
incomplete rings, ambiguous rotation with distinguishable curvature,
a sign-limited case and recovery after adding coherent rotation.
No measured velocities enter these tests.

## Sampling a simulated disc with the fixed tracer

The [zoom transfer](../../tools/ngc1744_zoom_transfer.py) accepts a
cosmological HDF5 snapshot, r00_t00.npz, sources.json from the fine
map preparation and a new output JSON path. It checks the tracer hash
and distance. Use an ideal Euler gas snapshot with thermal and kinetic
energy only. Specify the centre in fractional box coordinates, the
Cartesian peculiar bulk velocity in km/s, a disc normal and an in-plane
major axis. Fix these choices from the simulation before comparison.
The major axis defines positive x, the normal crossed with x defines y,
and the line of sight is sin(62°) y plus the signed cos(62°) normal.
The side parameter controls the vertical projection. Positive circular
motion recedes at positive x. Keep both side choices if unspecified.

Sample the midplane at the fine tracer pixels and at the existing
opposite sectors. The first field projects the full simulated gas
velocity relative to the bulk. The second projects a circular speed
from the local radial force relative to the centre. Both fields use
the same H I brightness and the same difference of coarse and fine
beam covariances. The calculation measures an incremental smoothing
effect using the observed light distribution. It does not model the
intrinsic neutral fraction, line-of-sight depth, spectral response or
the original fine beam acting on the velocity field.

The nine radial triplets retain the signed opposite-sector velocity
sum and the apparent acceleration contrast. The latter retains the
legacy field name `false_accel_m_s2`. Gas minus circular measures a
kinematic difference at fixed sampling. Beam minus direct includes
both pixel sampling and smoothing. A beam with positive weight on
undefined circular speed loses its circular comparison. Direct gas
and circular support are tracked separately. Sign and orientation must
stay fixed across models. This is a controlled sampling experiment on
a simulated disc, with no assumption that Group 434 is NGC 1744.

The [software tests](../../../tests/test_ngc1744_zoom_transfer.py)
cover harmonic rotation, vertical flow, flux weighting, unsupported
apertures and an end-to-end synthetic tracer with the archived beam
metadata. They use no measured velocity map or evolved galaxy.

### Sensitivity to the velocity zero point

For each complete triplet, `centered_accel_m_s2` subtracts the mean of
its 66 line-of-sight velocities before forming the signed difference of
squares. It uses the same projection factors, radii and contrast weights
as `false_accel_m_s2`. One additive velocity error cancels exactly.
Spatially varying velocity errors, an incorrect sky centre and streaming
can remain. Incomplete triplets have no estimate. Both versions are
retained for the beam experiment and the synthetic zoom observation.

This subtraction also removes physical information. For example, if all
pairs have speeds +70 and −60 km/s the centred statistic vanishes despite
a nonzero uncentred contrast. In general the subtracted term depends on
the difference of the two speeds, so a spherical halo can influence the
result even if its direct contribution to the squared-speed difference
cancels. Use this as a diagnostic of sensitivity to the systemic velocity.
The prespecified LOS sum remains the primary test.

With fixed flux and mask, each triplet has its own mean subtraction
matrix P = I − 11ᵀ/66, where 1 denotes the vector of ones. For Gaussian
velocity noise, the covariance block between triplets i and j becomes
P Cᵢⱼ P. For noise amplitude s the bias is s² times `centered_accel_bias`
and the covariance is s² times `centered_accel_cov2` plus s⁴ times
`centered_accel_cov4`. The cross covariance with the original LOS sum
is s² times `los_centered_accel_cov`. The [synthetic checks](../../tools/test_ngc1744_noise.py)
compare these expressions with direct Gaussian quadrature at two noise
amplitudes, including shared rings and a missing aperture. No observed
velocity enters these checks.

### Common systemic velocity under a centred spherical halo

The [transfer calculation](../../tools/ngc1744_beam_transfer.py) now
reports a secondary consistency check per complete triplet. For each
opposite pair form x = u₊ − u₋ and y = x(u₊ + u₋) − R p² Δg_bar,
converting the last term to (km/s)². Use the unsmoothed signed difference
of the inward baryonic forces in the prescribed disc frame before taking
any angular average. Circular balance with any centred spherical halo
requires y = 2 v_sys x across all 33 pairs. The fitted velocity is
(x·y)/(2 x·x). The norm of the residual divided by 2||x|| measures a
mismatch in km/s. Adding a constant to all u shifts the fitted velocity
by the same amount and leaves the mismatch invariant. A missing pair
or a vanishing norm of x gives no fit. A vanishing residual in each
triplet need not imply a common fitted velocity across triplets.

The CSV includes the fitted velocity and mismatch for the direct and
beam-smoothed predictions under each flow prescription. The latter
compares smoothed velocities to the same intrinsic baryon field to
expose the bias from finite resolution and uneven tracer light. The
fit is unweighted and uses noisy velocities on both sides of the
equation. A small norm of x can also amplify force errors. No probability
or selection threshold is assigned. Pressure, non-circular motion,
frame acceleration and halo asymmetry can all spoil circular balance.
The primary signed velocity statistic and forecast are unchanged.

### Minimum velocity change across all complete rings

The [spherical halo calculation](../../tools/ngc1744_halo_bound.py)
asks how closely one circular model can reproduce the entire pattern
of signed line-of-sight velocities. Use one systemic velocity s and one
enclosed mass per radius. The enclosed mass must be nonnegative and
nondecreasing. No NFW relation is imposed. Equal radii share a mass
across both sides and all angles. The mask selects complete rings by
light alone. A missing prediction on any required aperture suppresses
the corresponding comparison. Each aperture enters once.

Let m = G M(<R) in kpc (km/s)², b = R g_bar in (km/s)² and p > 0
be the absolute projection. For a sightline on side t = ±1 the velocity
is s + t p sqrt(b + m/R). Minimize the largest absolute error over all
sightlines. For a trial error e at fixed s set w = t(u − s). A negative
w + e is infeasible. Otherwise each sightline allows the interval

    R [(max(0,w−e)/p)² − b] ≤ m ≤ R [((w+e)/p)² − b].

Intersect the intervals at each radius. The running maximum of the
lower endpoints and zero gives the smallest possible ordered profile.
A solution exists exactly when the profile stays below every upper
endpoint. Bisection then brackets the optimum at fixed s.

Given a feasible error B, any improvement requires s between the largest
approaching velocity minus B and the smallest receding velocity plus B.
Changing s by d shifts every prediction by d, so the optimized error
changes by at most |d|. Subtracting the half-width of a search interval
from the lower estimate at the midpoint bounds the error from below
throughout the interval. Subdivide the interval with the smallest bound.
The upper bound uses predictions evaluated at an explicit feasible
profile. The JSON field spherical_halo_mismatch retains both bounds,
the feasible velocity and profile, and the ordered radii. A gap above
0.001 km/s after 512 subdivisions returns loose_bounds. The tolerance
controls optimization accuracy only.

The [analytic examples](../../tools/test_ngc1744_halo_bound.py) include
two rings with opposite offsets of 5 km/s and equal projected rotation
speeds. Independent systemic velocities fit exactly. One common velocity
requires a maximum correction of at least 5 km/s. For zero baryonic
force, unit projection, radii 1 and 4 kpc and symmetric speeds 100 and
20 km/s, nonnegative shell mass requires the inner speed to be at most
twice the outer speed. The minimum correction is 20 km/s.

The direct cold NFW prediction should admit zero error. The beam cases
compare smoothed velocities against intrinsic forces to measure false
discrepancies. The optimum measures sensitivity to bounded velocity
changes under fixed baryons, geometry and rotation sign. A nonzero value
has no assigned significance. Streaming, an asymmetric halo or a poorly
measured gas distribution can also produce a mismatch. The signed
velocity contrast remains the primary statistic. No observed NGC 1744
velocity or evolved zoom output entered the software tests.

### Separating angular mismatch from radial mass ordering

Astra 6.3 recommended a nested comparison before opening the observed
velocity field. An angular mismatch on one ring can set the worst
velocity error even if the mass ordering across rings is irrelevant.
The [calculation](../../tools/ngc1744_halo_bound.py) now minimizes the
error twice. Both fits use the same complete rings, sign, projection and
baryonic field. Each fits a single systemic velocity across all rings and
one nonnegative enclosed mass per ring. Only the second fit allows
enclosed mass to decrease with radius. The two optima can occur at
different systemic velocities. The relaxed fit is a mathematical control
and can imply negative shell masses.

The original error bounds remain at the top level of each supported
case. The relaxed fit appears under independent_ring_masses. For ordered
bounds [L, U] and relaxed bounds [l, u], ordering_cost_kms encloses the
extra velocity correction between max(0, L − u) and max(0, U − l).
A positive numerical separation requires L > u with a roundoff guard
of 1e-10 km/s. A zero lower bound leaves the ordering penalty unresolved.
A large angular discrepancy can mask a smaller radial discrepancy even
when the two optima agree. The penalty measures only the additional
maximum error. It neither locates a unique shell nor establishes the
significance of a difference between gravity models.

In [synthetic controls](../../tools/test_ngc1744_halo_bound.py), angular
scatter alone requires 10 km/s in both fits. Opposite velocity offsets
on two rings require 5 km/s in both. The declining enclosed mass example
at 1 and 4 kpc requires 20 km/s with the physical mass constraint and
zero without it. A truncated search with overlapping bounds gives no
positive identification. The cosmological question remains how often
halo shape and gas motions produce an apparent ordering penalty under
the same observational procedure in evolved hydrodynamic discs.

### Comparing the ordering penalty in a simulated disc

Pass `--baryon-snapshot` to [the zoom analysis](../../tools/ngc1744_zoom_transfer.py)
with a separate Newtonian force solution for the baryons in the input
hydro snapshot. The reader checks distinct files, epoch, physical box
width and time unit. The run records must separately establish the
gravity switches and identical baryonic sources. The reference needs
the AMR and gravity fields only. The calculation subtracts the centre
acceleration in each field and retains outward baryonic accelerations.
A reference aperture sharing the centre leaf lacks a resolved force.

Use the same complete rings selected from the tracer mask for all four
fits. The two velocity fields are the gas velocity and the circular
speed inferred from the total force. Sample each directly and after
incremental beam smoothing. Keep the reference baryon field unsmoothed.
A missing velocity or reference acceleration on the selected rings
prevents a fit for the corresponding case. No velocity selects a radius.

The report gives both mass fits under spherical_halo_mismatch. For
each gas minus circular or beam minus direct comparison, ordering_shifts_kms
subtracts the upper endpoint of the second penalty from the lower
endpoint of the first and vice versa. The resulting interval propagates
numerical bounds only. A positive lower endpoint for gas minus circular
means the adopted gas velocities require a larger correction from shell
ordering than the circular prediction under the same sampling. Gas
pressure, non-circular motion and projection can all change the result.
The inferred spherical mass is a diagnostic of the sampled velocities.
No claim about the actual density of a simulated halo follows.

The [synthetic HDF5 test](../../../tests/test_ngc1744_zoom_transfer.py)
pairs a harmonic force field with a zero baryon reference. Only the
rings at 104 and 184 arcsec have tracer coverage. We prescribe projected
speeds corresponding to 100 and 20 km/s. With q = sqrt(184/104) the
minimum LOS correction is sin(62°) (100 − 20 q)/(1 + q), approximately
27.81 km/s. Independent nonnegative masses fit both speeds exactly.
The numerical bounds contain the analytic correction for direct
sampling and for a narrow beam with no mixing between apertures. The
test prescribes the gas velocities independently of the force. It
checks the diagnostic and gives no occurrence rate for evolved galaxies.

### Fixed-source comparison on the simulated disc

Use [the zoom transfer tool](../../tools/ngc1744_zoom_transfer.py) with
`--cutout L N` on a verified Newtonian CDM hydro snapshot. This option
replaces the separate baryon snapshot. It deposits gas, stars and physical
sinks once, solves Newtonian and QUMOND gravity for that distribution,
and adds CDM only to the total Newtonian source. The periodic cube has
no imposed external field. Repeat with `--cutout L 2N` and
`--cutout L+1 2N --anchor-level L`, supplying evaluated integers.
Compare the total reconstruction with the stored AMR gravity and inspect
the [native ring checks](../../tools/rar_zoom_cutout_compare.py) before
interpreting a difference.

At each H I tracer and each aperture, subtract the centre acceleration,
project radially, and convert positive inward acceleration to a circular
speed. Project along the same line of sight as the simulated gas before
applying the incremental beam. Any positive tracer weight on an unsupported
speed invalidates that aperture. The direct Newtonian baryon acceleration
remains signed and unsmoothed. The same flux mask selects rings for all
eight fits, including those with insufficient force coverage.

In the report, qumond minus halo compares two fixed-source circular
predictions. Halo minus circular measures the reconstruction offset
relative to the native AMR prediction. QUMOND minus gas also includes
non-circular motions and pressure in the original hydro run. Using the
NGC 1744 sampling and light distribution tests the measurement procedure.
It does not identify a simulated disc as NGC 1744 or provide a live
QUMOND gas prediction. No observed velocity enters the calculation.

### Forward comparison with a cold spherical halo

The aperture fit treats a smoothed centroid as the velocity at one
radius. This can produce a positive shell penalty even for a physical
halo. In the [synthetic example](../../tools/test_ngc1744_forward_halo.py),
a constant enclosed GM gives 100 and 50 km/s at 1 and 4 kpc. With
90/10 and 10/90 light fractions, the two centroids correspond to
95 and 55 km/s. Assigning them to 2 and 3 kpc yields a decreasing
inferred mass. The original halo reproduces both mixed velocities exactly.

The [forward test](../../tools/ngc1744_forward_halo.py) compares the
same beam centroids with a cold circular halo model evaluated at the
actual tracer positions. It uses all illuminated tracers contributing
to the selected apertures and fits one systemic velocity. Define
t = sqrt(GM) and B = R² g_bar in consistent kpc and km/s units.
The projected velocity relative to systemic is
p sqrt(t² + B) / sqrt(R), with signed projection p. The prefix maximum
of max(0, −B) bounds t² from below by reality and mass ordering.
Above this floor the correction sqrt(t²+B) − t lies between zero and
its value at the floor. Group sorted distinct radii into at most 128
contiguous groups. Bound t in each group by ordered endpoint variables,
using a single variable for a singleton. For each sign of the LOS error,
use the smaller allowed contribution from each tracer, reversing endpoint
choice for negative coefficients. Nonnegative normalized beam weights
preserve these inequalities. Minimizing the common error in the resulting
linear program gives a numerical lower bound. Grouping and independent
correction intervals can make it weak.

For the upper bound, infer trial masses from the intrinsic velocities,
fit an ordered sequence by weighted isotonic regression, impose the
reality floor and recompute the full mixed velocities. The midpoint
of the extreme residuals gives the optimum offset for this example.
Only the upper bound uses the intrinsic velocities as a seed. Bounds
are numerical estimates under the adopted beam and fixed baryons.
A zero lower bound alone is inconclusive. A positive lower bound on the full mismatch tests the entire cold
spherical model, including circular motion. That bound alone cannot
isolate shell ordering or exclude hydrodynamic ΛCDM. The fixed-field
transfer reports this comparison only for zero dispersion and radial
flow. For zoom gas velocities, the comparator still assumes cold orbits.

### Separating the shell constraint after beam mixing

The forward report now also fits one independent nonnegative mass per
distinct illuminated source radius. Each fit retains a single systemic
velocity, the same sky positions and flux weights, and the same signed
baryon field. Exact equality of sampled radii ties the mass across
azimuths. Nearly equal radii remain separate, so the relaxed fit can
allow very rapid variations.

For the independent fit let D be the minimum B over each radius.
Use x = sqrt(GM + D) and x ≥ sqrt(max(0,D)). The difference
sqrt(x²+B−D) − x is nonnegative and largest at this lower limit.
The sparse linear relaxation becomes exact for an azimuthally constant
B on each radius. For the ordered fit, a second relaxation uses
t² = GM + C when the common median C of the tracer B values is positive.
Subtract C from B in the correction and raise the floor on t accordingly.
Both parameterizations preserve ordering. Take the larger lower bound.
Recompute the actual mixed velocities for trial masses from the linear
solutions as well as those inferred from the intrinsic velocities.
Only feasible profiles contribute upper bounds.

The ordering cost is the difference of the two optimum maximum absolute
LOS residuals, in km/s. Subtract opposite interval endpoints and clip at
zero. The numerical lower bounds include a downward allowance of
0.000001 km/s. This allowance is unrelated to observational uncertainty.
An interval spanning zero can reflect weak bounds. The test assumes
a cold disc and the specified source and beam. Real gas requires separate
controls for pressure, streaming and uncertainties in the baryon field.

Two analytic software tests distinguish the effects. Mixing the 100 and
20 km/s circular speeds at 1 and 4 kpc with the same 90/10 weights
gives a shell cost of 16 sin(62°) km/s even with a common baryon
contribution B of 900 kpc (km/s)². In a second test, opposite-sector
midpoints differ by 10 km/s between two rings. Both fits require a
5 km/s correction, and the shell cost is zero. Neither example uses
observed velocities.

### Simultaneous noise bound for the forward shell cost

The [disc job](../../tools/ngc1744_disc.sbatch) also computes
[velocity-blind noise factors](../../tools/ngc1744_shell_noise.py) from
the fine H I mask and the incremental beam. Both halo fits use a free
common systemic velocity. Adding a vector e of aperture errors can
change either optimum maximum residual by at most half the range of e.
To see this, absorb the midpoint of the extreme errors into the systemic
velocity, apply the triangle inequality and interchange the two data
vectors. The difference of the optima can change by at most the range.

For each unit pixel noise covariance, propagate the fixed light weights
to aperture centroids. Bound half the range using all pair differences
or the largest absolute deviation from the mean. For each construction
sum the two-sided marginal Gaussian tail probabilities and solve for a
sum of 0.05. Choose the smaller bound using only the fixed covariance.
No independence among the resulting contrasts is required. Take the
larger factor over independent pixels and the fine-beam correlation
model. The guarantee presumes one of these Gaussian models, fixed
orientation, flux, geometry and baryons, with no velocity-based masking.

For pixel standard deviation s in km/s, multiply the reported worst
ordering-cost factor by s. Subtract this amount from the numerical lower
endpoint and add it to the upper endpoint, clipping the lower endpoint at
zero. This covers the noiseless optimum difference conditional on the
model and numerical bounds. It does not bound the changes in individual
linear-program estimates or give a 95 per cent detection probability.
The maps contain no measured velocity uncertainty. Use a separate
noise estimate before applying this interval.

### Comparing forward shell costs in a simulated disc

The [zoom transfer](../../tools/ngc1744_zoom_transfer.py) samples the
Newtonian baryon force at all tracer positions and aperture centres
for both a separate force snapshot and a reconstructed cutout. The
separate snapshot must use the same baryons, centre and orientation.
Matching box and time units alone cannot verify the mass distribution.

Use `forward_ordering_shifts_kms` for differences in P after fitting
through the common beam. The older `ordering_shifts_kms` treats each
velocity as local to the aperture centre even after smoothing. All
forward comparisons retain the same flux-selected complete rings.
A missing fit gives a null shift. For A minus B, intersect the interval
[P_A lower − P_B upper, P_A upper − P_B lower] with the symmetric
interval bounded by the range of the centroid differences. A shared
velocity displacement between fields cannot change P. The interval
describes numerical bounds, without measurement or source uncertainty.

Gas minus circular measures the change from replacing the native
circular prediction with the projected gas flow. Pressure, streaming,
and vertical motion can enter together. The cutout also supplies
QUMOND minus reconstructed halo and reconstructed halo minus native
circular. Check the latter before attributing a difference to gravity.
The cutout fixes the mass distribution and uses periodic boundaries.
The synthetic mixture in the [integration test](../../../tests/test_ngc1744_zoom_transfer.py)
checks the analytic 16 sin(62°) km/s difference using a separate
baryon map. No evolved galaxy or measured H I velocities enter the test.

### Projected motions in the zoom disc

For every direct and beam triplet, `motion_direct` and `motion_beam`
split the gas minus circular contrast into radial flow, vertical flow,
and the excess of azimuthal speed over the native circular speed.
Each velocity component uses the same signed line of sight after
subtracting the bulk velocity. Use the same H I weights before taking
any quadratic contrast. A tracer without circular support invalidates
the decomposition wherever the tracer supplies positive light.

For gas velocity vector g, circular vector c and component d, evaluate
the contrast at (g+c+d)/2 and subtract the contrast at (g+c−d)/2.
For the linear velocity sum and both quadratic acceleration contrasts
the three differences sum to the original contrast difference.
The convention splits quadratic cross terms equally. A uniform vertical
velocity cancels in the centred acceleration and velocity contrasts,
but can change the uncentred acceleration. Azimuthal excess alone
cannot identify pressure support.

The nonlinear shell cost need not split additively. Each value in
`motion_shell_cost_change_limits_kms` bounds the absolute change in P
upon removing one component while holding all other velocities,
forces and beam weights fixed. The bound uses the range of projected
component velocities over all complete rings. Null indicates missing
support. A large bound alone supplies no evidence of a large effect.
