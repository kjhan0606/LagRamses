# Comparing two bends at similar baryonic acceleration

For the contribution of the full three-dimensional QUMOND solution
to a six-ring bend, see the [fixed-source force split](rar_zoom_field_split.md).

Run `provenance/tools/rar_zoom_equal_gbar.py CUTOUT.json PAIRS.json --tolerance-dex T`
on the output of `rar_zoom_cutout_compare.py`. This reads the existing force
tables. Specify T and the physical ring grid before inspecting the rotation
curve. No matching tolerance is assumed. Use the pilot galaxies to assess
the achievable tolerance and the sampling scale before any held-out test.

At each stride (1, 2 or 4 ring intervals), form all ordered inner and outer
triplets with disjoint radial spans. Require the two central log10 Newtonian
baryon accelerations to differ by at most T dex separately in all three
reconstructions (base, wider box, finer cells). Keep matches with
nonpositive flank or total acceleration in the inventory as unsupported.
The model force gaps never enter the matching rule.

For each triplet, subtract the line through the two flanks in log radius
and log acceleration from the middle value. Positive values indicate an
upward bend. With circular speeds this is twice the corresponding
log-speed bend because the linear log-radius term cancels. Report each
bend and its outer-minus-inner difference for baryons, empirical RAR,
QUMOND, reconstructed baryons plus CDM, and the stored native force.
Subtract each CDM control's difference from the QUMOND difference.
The signed gap is stable in this test only if all six comparisons agree
in sign. The minimum absolute gap is a sensitivity diagnostic in dex.

Inspect both radial spans. Equal strides need not give equal widths in
kpc. Require six disjoint native ring leaf sets and no central leaf
hits. The cutout stores midplane_leaf_labels for every radius and ray.
Labels encode unique (level, row) pairs within one snapshot. Zero denotes
the central leaf. Never compare labels between snapshots. Check counts
and triplet overlaps against the original AMR sampling report.

For each matched pair native_shared_leaves_between_windows counts the
intersection of the two unions of triplet leaves, including reuse at
different angles. Repeated samples within one ring count only once.
The pair power forecast uses native_support_certified to retain measured
pairs. Older cutouts without labels report null overlap counts and use
the previous sufficient bound on the radial gap from the maximum leaf
diagonal. A failed bound leaves overlap unknown in older cutouts.
The leaf test cannot establish FFT resolution, independent errors,
force convergence or a detection. Rows can reuse the same rings.
The stored force can also differ in epoch from the reconstructed field.
All comparisons here condition on one source snapshot. The observable
gas motion and independent cosmological predictions require separate tests.

## SPARC pilot feasibility

The [pilot runner](tools/rar_pilot_equal_gbar.sbatch) takes one full Git
revision. It reads only columns 0, 3, 4 and 5 of the three specified SPARC
mass models in the pinned archive. It reports the smallest central
acceleration mismatch achievable within each galaxy and the minimum
common tolerance that permits at least one pair per galaxy. If a pilot
has no admissible pair, the latter result is null. These are feasibility
limits. They do not determine the largest physically acceptable mismatch.

Use the existing baryonic screen's radial cuts (inner radius at least
1 kpc, spans 0.5 to 4 kpc, equivalent baryonic speed at least 10 km/s).
Keep all disjoint same-stride pairs regardless of bend amplitude or sign.
The nominal and robust comparisons use the same eligible windows.
The nominal offset uses disc M/L 0.5. The robust offset is the largest
absolute log ratio over a shared disc M/L from 0.3 to 0.7 at fixed bulge
M/L 0.7. Each centre's Newtonian acceleration is a positive affine
function of the common M/L on this interval. The derivative of their
ratio has constant sign or vanishes, so its extreme values occur at the
endpoints. Radially varying M/L is outside this calculation.

At each diagnostic tolerance (0, 0.01, 0.02, 0.03, 0.05 and 0.10 dex),
the output includes the total pair count and the maximum count whose
complete radial spans can be packed without touching. This conservative
geometric count does not account for the beam or common uncertainties.
The archived SPARC decomposition and the numerical zoom cutouts use
different source estimates. A catalogue match must be checked again on
the reconstructed fields before it can be used in the model comparison.

## Covariance and smooth trends

Run `provenance/tools/rar_zoom_pair_power.py CUTOUT.json NOISE.json OUT.json --tolerance-dex T`.
Supply the full list of `radii_kpc` in cutout order and a positive definite
`log10_acceleration_covariance_dex2` matrix in the noise JSON. A covariance
of velocities in km/s would have the wrong units. The forecast uses
midplane forces and externally supplied errors. Beam effects and gas
motions need to enter the observational predictions separately.

Keep all measured pairs with certified native support, including those
whose model ordering changes. The matrix W takes the outer bend minus
the inner bend of each pair. If the ring covariance is L Lᵀ, retain the
right singular vectors of W L with nonzero singular values. Multiplying
these rows by the inverse of L gives uncorrelated unit-variance coordinates
for second moments (statistical independence additionally requires Gaussian
noise). Ring weights in the output follow `used_radii_kpc`. Each row of
the distance matrix represents a QUMOND reconstruction. Columns represent
the three reconstructed halo fields and the stored native field.
The linear statistic maximizes the minimum signed separation over all
12 combinations at noise standard deviation at most one. A zero weight
vector indicates that the calculation found no positive common margin.
A positive distance for every fixed pair need not give a common margin.

When coarse CDM force decompositions are present, balanced_coarse_cdm
keeps the same ring selection, balanced contrasts and covariance. The
three additional controls retain baryons and only the finest initial
CDM class in each reconstruction. The cutout solver subtracts the
coarse force before taking the azimuthal median. A nonpositive retained
force on a used ring leaves the stress test unresolved without changing
the baseline sample.

First apply the original weights to all nine additional combinations.
The frozen_joint_minimum includes the original twelve combinations.
A negative value means at least one control reverses the signed ordering
for the original statistic. The expanded calculation then optimizes
a new common direction over all 21 combinations. A positive lower bound
after reoptimization cannot rescue a failed frozen prediction. The new
direction would need independent validation. The removed particles
carry real mass. Removing their instantaneous contribution probes
sensitivity to the sampled field and cannot undo their effect on galaxy
formation or replace a second higher-resolution evolution.

The rank is important even when every input pair is local. If the rank
equals the number of used rings minus two, linear combinations recover
all shape information apart from a normalization and a log-radius slope.
Such a joint score cannot isolate local physics. The second calculation
removes a free quadratic in log radius across the used rings. This
sensitivity check can absorb real features and leaves higher smooth
orders unconstrained. In particular, the contrast of x² at a triplet
with log radii a, b, c is −(b−a)(c−b). Its paired difference need not
vanish at equal index stride.

The [synthetic test](../../tests/test_zoom_pair_power.py) uses 13 rings
with equal baryonic acceleration. Its 46 pairs span all 11 shape
coordinates. With the specified illustrative covariance a smooth
0.05 log10²(R/kpc) difference gives a linear margin of 1.264 before
removing the quadratic and below 1e-10 afterwards. An added 0.03 dex
feature at 5 kpc leaves 2.086 after this projection. These values check
the estimator and have no observational significance.

## Cancel a common quadratic within each pair

For each triplet let p be the product of the two adjacent log-radius
intervals. The balanced contrast is twice the difference between
p_inner times C_outer and p_outer times C_inner, divided by the sum
of the two p values. A common quadratic cancels because each bend
responds as minus p times the quadratic coefficient. Equal products
recover the ordinary pair difference. The sum of absolute weights
remains four. A single pair still yields one statistic even when
fitting a free quadratic to the original difference consumes all
available information. The balanced statistic changes the estimand
and weights unequal spans differently. A cubic trend can survive.

The output includes the individual balanced gaps, marginal standard
deviations and a joint analysis with the propagated ring covariance.
The 13-ring synthetic check gives rank 10 and a margin below 1e-10
for the smooth example, rising to 2.086 with the local feature.
Agreement with the globally projected result follows from spanning
the full quadratic-free space in this example. Do not assume such
agreement on a sparse set of matched pairs.

## Astra review and a single preselected pair

Astra recommended testing whether an independently constrained halo
response can reproduce a single signed feature. A collection of 46
pairs can reconstruct the full space of 10 coordinates after removing
a quadratic on 13 rings. Adding pairs alone cannot establish locality.
Fix the pair and direction before inspecting halo predictions or
observed velocities. Overlapping prediction intervals preclude a claim
of discrimination for the selected pair. Without independent constraints
on the response range, discrimination remains undetermined.

The [single-pair test](tools/rar_one_pair.py) implements a proposed
selection rule. The reference at each ring is the scalar simple-nu
prediction g_s = g_bar (1/2 + sqrt(1/4 + a0/g_bar)). The 3D QUMOND field
must come from a separate solve. The scalar reference removes the direct
radial response for the same interpolation function. The remaining
difference can also contain projection, boundary and discretization errors.

Run `rar_one_pair.py INPUT.json LOCK.json` on a velocity-blind input.
The JSON contains radii_kpc, tolerance_dex, minimum_spacing_kpc,
a0_m_s2, error_multiplier, log10_acceleration_covariance_dex2 and cases.
Each case contains only baryon_m_s2 and qumond_m_s2 on the same radial
grid. Specify a positive minimum spacing from resolution information
and a forecast covariance independent of the held-out velocities.
Check beam coverage and AMR support separately. Use the same geometry
and source variants in both stages. For each matched pair evaluate
the balanced contrast of log10(g_Q/g_s) in each case. Require a common
sign and maximize the smallest absolute contrast divided by the propagated
standard deviation. Resolve exact ties by stride and then radial order.
No signed match means no comparison. The selection score measures
departure from the scalar law and cannot measure halo discrimination.

Archive the inputs, source revision and lock before releasing the control
profiles. The lock fingerprint is SHA256 of sorted compact JSON with
separators comma and colon, as in fingerprint(). Use
`rar_one_pair.py INPUT.json RESULT.json --compare LOCK.json FAMILY.json`.
FAMILY contains lock_sha256, provenance and models. Each model maps
every input case name to the predicted **total** inward accelerations
in SI units on the original rings for the same prescribed baryons.
The comparison verifies the lock and applies the identical contrast
and scalar subtraction. Expand each model family envelope by the
specified error multiplier times the common projected standard deviation.
Require the entire QUMOND envelope to lie farther in the registered
direction than every control. A reversed separation fails. The interval
rule is a sensitivity test without a calibrated false-positive rate.

A fingerprint detects substitutions relative to the archived record.
External records must establish when the choice was made and whether
the models span a credible range of independent hydrodynamic halo
responses. The [tests](tools/test_rar_one_pair.py) use invented profiles
and do not supply a physical response range or an observed detection.

## Transferring a simulated halo onto a fixed disc

Use [rar_zoom_halo_transfer.py](tools/rar_zoom_halo_transfer.py) to
evaluate a conditional halo family on the same baryon distribution used
for QUMOND. Prepare a target plan with the single-pair inputs above,
replacing both acceleration vectors in each case by arrays of signed
inward acceleration in m/s², indexed by radius then azimuth. Add
scale_factor, azimuths_rad (uniform from zero over one full circle),
donor_ids and azimuth_shifts (distinct integer sample rotations).
A positive shift moves a feature toward increasing azimuth. The angles
are relative to the major axis in each disc frame. The source convention
must match the centre-subtracted accelerations of rar_zoom_source.py.

Run `rar_zoom_halo_transfer.py PLAN.json LOCK.json` before opening any
halo control. Archive the plan and lock with the prior selection of
donor snapshots, resolutions, feedback variants, and disc orientations.
The lock includes the full angular maps as a hash because identical ring
medians can hide different angular structure. A second invocation uses
`rar_zoom_halo_transfer.py PLAN.json OUT.json --compare LOCK.json DONORS.json`.
DONORS maps each registered identifier to a path relative to the manifest
for one [zoom source report](tools/rar_zoom_source.py). Use separate
identifiers for each feedback or resolution variant. All donors must
cover exactly the target radii and azimuths at the target scale factor.

For each signed sample, subtract the donor baryon field from the
reconstructed Newtonian total. Rotate the difference through each
registered angle, add the target Newtonian baryon field, then take the
ring median. Newtonian superposition applies before taking medians.
The median of a sum can differ from the sum of medians. The QUMOND
prediction always comes from the target field solve. The [tests](../../tests/test_zoom_halo_transfer.py)
compare the transfer with a direct Poisson solve after replacing an
asymmetric stellar source on a 32 cubed periodic grid.

The resulting family retains the halo response to the donor galaxy.
The donor cannot relax in the replacement disc. A physical interpretation
requires independent evidence for donor selection, simulation physics,
source alignment, resolution, finite-volume errors, and sampling of
the allowed responses. Verify source and executable provenance outside
the transfer tool. No held-out velocity or live halo evolution enters
the transfer.

## Four-diameter velocity bends in the zoom frame

The [zoom octant comparison](tools/rar_zoom_octants.py) works on a single
CDM report from [rar_zoom_source.py](tools/rar_zoom_source.py). Choose
three increasing zero-based ring indices, the physical viewing inclination
in degrees and the major axis before viewing the velocity predictions.
Use a uniform azimuth grid divisible by eight. For example, on a compute
node with a report containing three registered rings use
`rar_zoom_octants.py INPUT.json OUTPUT.json --inclination 55.1 --indices 0 1 2`
with the Python interpreter. A report must include the three Cartesian
centre accelerations in SI. Do not impute zeros for older reports.

The comparison uses identical baryons for QUMOND and both Newtonian
controls. Subtract the baryon acceleration from the total at every
azimuth. Add the azimuthal mean of the difference back to the signed
baryon field for the axisymmetric control. An azimuthal mean need not
correspond to a spherical mass profile. The angular shift is the bend
from the full field minus the bend from the mean control. Subtracting
the shift from the QUMOND minus mean gap gives the QUMOND minus full
gap. Any nonpositive selected total invalidates the corresponding
speed comparison. Preserve the locations of such samples.

Zoom reports use inward projections of the acceleration relative to
the chosen centre. Recover the periodic box values by subtracting
the projection of the central acceleration on the outward radial
unit vector from each relative inward acceleration. Apply the change
after solving each field equation and before taking square roots.
The [DDO 52 archive](results/ddo52_outer_1746240/README.md) used box
accelerations. The three-mesh vector runner now stores both conventions
in frames.csv. The relative-frame interval remains blank when any
selected QUMOND acceleration is nonpositive. The centre is sampled
by trilinear interpolation, independently for each solved field.
The comparison tests sensitivity to the reference acceleration.
The central grid force need not equal the bulk acceleration of a
galaxy. Neither convention models a change in the external Newtonian
field entering the QUMOND source.

The [tests](../tests/test_zoom_octants.py) exercise an asymmetric
synthetic halo and a direct periodic solve. No observed gas velocity
or completed cosmological zoom enters the tests.

## Native gas velocities at the same 24 locations

The [cutout comparison](tools/rar_zoom_cutout_compare.py) accepts
`--gas-view VIEW.json` in addition to the registered centre, disc normal,
major axis, radii and mesh. For example, a view for three consecutive
radii could contain

```json
{"indices":[0,1,2],"inclination_deg":55.1,"systemic_kms":[0,0,0]}
```

Replace the example bulk motion with the Cartesian peculiar velocity
of the galaxy in km/s. The indices refer to the supplied physical
radii in increasing order. Register all choices before comparing
models. The disc normal fixes positive rotation and the major axis
fixes azimuth zero. For unit normal z and major axis x, the sightline
is sin(i) times z cross x plus cos(i) times z.

At the eight azimuths per ring, read gas density, Cartesian momentum,
total energy and the native force from exactly the same AMR leaves.
Use only snapshots compatible with the ideal Euler energy reader.
Subtract bulk velocity before projecting gas velocities. The three
signed contributions are v_phi cos(theta) sin(i), v_R sin(theta) sin(i)
and v_z cos(i). Their sum must equal the Cartesian projection. Report
the alternating velocity and the log-radius bend separately for each
component. Compare point values with equal angular weights. No H I
emission, beam averaging, or pressure correction enters the measurement.

For each cutout, decompose the signed QUMOND minus gas bend as
(QUMOND minus reconstructed CDM total) plus (reconstructed CDM total
minus native gravity) minus (gas minus native gravity). The second
term includes force sampling, centre subtraction and boundary choices.
The third includes the actual gas dynamics and any mismatch between
the stored force and velocity epochs. The analysis requires 24 distinct
native leaves away from the centre and positive inward accelerations
for all three gravity predictions. Unsupported comparisons are null.
Raw diagnostics remain available. Distinct leaves alone do not prove
resolution convergence. Verify the force epoch and physical source
budget before interpreting a snapshot.

The QUMOND calculation uses the baryons from the input snapshot.
The gas velocity is a single measured field from the input run.
The decomposition does not predict gas evolved under QUMOND.
[Tests](../tests/test_zoom_octants.py) cover a synthetic HDF5 snapshot,
all three cutout geometries, vertical and in-plane velocity harmonics,
bulk translations and unresolved samples.

## Finite beam on the simulated midplane

Add a symmetric positive definite `beam_cov_kpc2` matrix to the view
to enable the [beam diagnostic](tools/rar_zoom_beam.py). Supply a
Gaussian covariance in physical square kpc along the projected major
and minor axes. Convert angular FWHM to physical standard deviations
before forming the covariance. An optional `azimuths` value sets the
number of samples per ring, a multiple of eight with default 64.
For example, the following view assumes a 0.1 kpc circular dispersion
and equally spaced rings from 0.1 through 4.0 kpc in 0.05 kpc steps.

```json
{"indices":[18,38,58],"inclination_deg":45,"systemic_kms":[0,0,0],
 "beam_cov_kpc2":[[0.01,0],[0,0.01]],"azimuths":512}
```

At each of the 24 sky positions integrate the projected velocity
against a five-sigma Gaussian times midplane gas density and polar
area, then divide by integrated weight. A common constant thickness
and projection factor cancel. Apply identical weights to gas, native
gravity, reconstructed total gravity and QUMOND. A nonpositive inward
force inside any aperture invalidates the corresponding circular model.
The reported shift is the beam-averaged QUMOND minus total bend
difference less the point-sampled difference, in km/s.

Read the sampling diagnostics before interpreting the shift. The
effective leaf count equals the reciprocal sum of squared normalized
weights after grouping repeated samples of each AMR cell. The maximum
radial and azimuthal spacings in units of the narrowest beam dispersion
are conservative upper bounds. Repeat with smaller radial steps and
more azimuths at fixed physical apertures and verify numerical stability.
The three FFT cutouts share a native gas field. Varying the FFT pitch
alone cannot establish convergence of gas dynamics. Midplane density
assumes constant emitting thickness and neutral fraction. Comparison
with observed H I requires independent constraints on both and on
line-of-sight mixing. No radiative transfer enters the diagnostic.

## Finite vertical extent and projected gas mixing

Add `"heights_kpc":[-0.15,-0.05,0,0.05,0.15]` to the example beam
view to compare a finite gas layer with the midplane. Use a symmetric
increasing grid with a central sample at zero. Heights are physical
kpc along the registered normal. Keep the same 24 sky positions.
For disc coordinates (x,y,z) and inclination i, the projected minor
coordinate is y cos(i) − z sin(i), orthogonal to the sightline.
Extend the radial grid by at least max |z| tan(i) beyond the
deprojected five-sigma margin. All planes must fit inside each cutout.

The slab calculation samples density, velocity and stored gravity
from the same AMR cells and interpolates both reconstructed fields at
the corresponding three-dimensional positions. It integrates density
times the beam response over cylindrical volume with trapezoid
weights in radius and height. Normalize once per sky aperture after
summing over all heights. Inspect `slab` and `beam` in each octant
report. The thickness shifts subtract the midplane beam result from
the slab result. Vary the height spacing at fixed extent, then increase
the extent independently. A single choice cannot demonstrate convergence.

Off-plane circular speeds use the inward cylindrical acceleration
at each height. They provide a reference for radial support only.
Pressure, vertical motion and other departures from circular orbits
can change the gas measurement. The weights include all gas phases
and assume a constant neutral fraction. No H I brightness prediction
or independent QUMOND gas evolution follows from the slab diagnostic.

The synthetic regression compares a five-plane asymmetric velocity
field against direct sums over all 24 apertures, checks the sign of
the height projection, and exercises all three FFT cutouts on a mock
HDF5 snapshot.

## Native gas streaming in the third azimuthal harmonic

Each beam and slab now includes a native_streaming diagnostic.
At every sampled radius and height subtract the local circular speed
from the gas tangential speed using the centre-relative native inward
acceleration. For radial speed and tangential residual separately,
measure twice the equal-angle mean of the velocity times exp(−3i phi).
The reported real and imaginary parts follow the convention
Re[A exp(3i phi)]. The in-plane RMS is sqrt((|A_R|² + |A_phi|²)/2).
The midplane knot RMS gives the three radii equal weight. The peak
covers all rings touched by the beam plus the three midplane knots.

Project the third harmonic, vertical motion and remaining in-plane
motion separately with the same density and beam weights. The three
signed contributions sum to gas minus native circular motion for
each alternating velocity and the radial bend. Equal angular weighting
precedes beam integration so density variations alone cannot define
a velocity harmonic. A nonpositive inward acceleration anywhere on
a required circle invalidates the decomposition, even if the affected
azimuth lies outside a bright aperture. Fewer than 16 azimuths also
suppress the result. Check angular convergence and AMR leaf reuse
before interpreting any coefficient.

The RMS describes one simulated gas field. The paired DDO 52
continuity calculation instead measures a difference between two
possible flows. Constraining the difference requires an assumption
about both flows. The same simulated disc viewed through different
FFT cutouts supplies only one native sample. A population constraint
requires resolved evolved galaxies with comparable gas and disc
properties and a specified conversion from all gas to H I.

## Signed acceleration differences between central rings

For every supported pair retain the log ratio of outer to inner
acceleration at the central rings separately from the bend. Also
record the outer-minus-inner difference of the linear excess over
the baryon field. The excess subtracts the ring medians, so the
result need not equal the median of a separately sampled dark field.
The native excess uses the reconstructed baryons in each case.
Neither diagnostic enters pair selection. For finite tolerance the
empirical ratio need not vanish. Do not substitute the benchmark
signs for the measured CDM and QUMOND fields.

An isolated thin Kuzmin disc has a shifted point potential in each
half-space. For scale length b, the radii b/sqrt(6) and 2b/sqrt(3)
have the same radial Newtonian acceleration but different total
one-sided fields. The analytic simple-nu QUMOND acceleration increases
between the two radii, approaching a ratio sqrt(2) in the deep limit.
An added spherical NFW halo gives a decreasing total acceleration.
The synthetic regression checks the analysis of supplied fields,
without testing the accuracy of the numerical Poisson solvers.

## NGC 2403 signed excess and joint speed envelopes

Run [the pilot job](tools/ngc2403_excess.sbatch) with a full commit ID on
Grammar. The only input table comes from [job 1324385](results/ngc2403_external_halo_1324385/README.md).
The four discrete disc M/L values are 0.29, 0.41, 0.50 and 0.70.
Apply the pilot triplet cuts above to the reconstructed baryon speeds at
all four values. Count each centre pair once across strides. Rank by
maximum absolute baryonic offset across the four values. Keep every pair
even if no match passes the scan. Array entries follow the M/L order.

The signed statistic subtracts the inner value of g − gbar from the
outer value. The observed range uses independent speed intervals of
one quoted error and a single positive acceleration scale s for both
radii. At fixed mass-map deprojection the scale equals
(3.16 Mpc / D) [sin(63 degrees) / sin(i)]², for D from 3.00 to 3.32 Mpc
and i from 60 to 66 degrees. The ratio rescales observed accelerations.
The QUMOND and baryon fields retain the archived acceleration values.

The separate simultaneous test uses all 64 rings, independent of pair
selection. At speed-error multiplier k, let L and U denote accelerations
from the lower and upper speed endpoints, clipping the lower speed at
zero. Write b for baryon acceleration. For any nonnegative nonincreasing
excess, require s U_i ≥ b_i at each ring and
s (U_i − L_j) ≥ b_i − b_j for every i < j. Sufficiency follows by
choosing the excess at i as the maximum of zero and all s L_j − b_j
from i outward. For a fixed QUMOND field Q, require s L_i ≤ Q_i ≤ s U_i.
Intersect all scale bounds, then bisect k to obtain the minimum feasible
multiplier separately for each hypothesis and M/L.

The monotone class includes spherical NFW and permits arbitrary declining
profiles, even profiles with unphysical enclosed mass. A feasible solution
need not correspond to NFW. A core can violate monotonicity. The multiplier
is a deterministic sensitivity measure under circular motion. No confidence
level follows without a noise model and controls for correlated errors,
noncircular flows, beam effects and numerical force uncertainties.

### Including spherical haloes with cores

The same job also reports two fits with nonnegative, nonincreasing
spherical **density**. Such haloes may have increasing acceleration.
The earlier decreasing-excess check imposes a different condition.
Neither test specifies a halo mass prior or predicts the frequency of
a profile in cosmological simulations.

For each sampled radius R set x = R³ and m = R² (g − b), proportional to
volume and enclosed halo mass. Include the origin (0,0). A spherical
profile exists precisely when m can be chosen nondecreasing and concave
in x. Each secant slope then gives a constant shell density up to a
positive factor. The last shell may end at the outermost radius.

At a given scale and error multiplier, use the lower mass bounds as
points in the (x,m) plane. The smallest admissible mass at a ring is
the maximum of all earlier or current lower bounds and all chords
between lower bounds bracketing the ring. To see sufficiency, maximize
a weighted average of the lower bounds over nonnegative weights summing
to one with weighted mean x at most the ring volume. The value increases
weakly with the allowed volume and is concave by mixing solutions.
An extreme solution uses a single earlier point or two points with
the volume bound saturated. Every admissible profile dominates each
average by concavity and monotonicity. Compare all candidates with
the upper bound. Each comparison is linear in the single scale s, so
interval intersection and bisection apply as above.

For each M/L, density_vs_observed uses the observational geometry range.
density_vs_qumond fixes s = 1 and centres the speed intervals on the
3D QUMOND prediction. The latter measures the smallest change in units
of the quoted ring speed errors needed to mimic QUMOND with a spherical
halo. A zero minimum indicates compatibility at sampled radii only.
Both fits save a common scale and the corresponding halo acceleration
at each radius. Their witnesses may differ. No joint fit to both curves
or statistical rejection follows from the two separate minima.

## Off-plane forces at the same cylindrical radius

Use `rar_zoom_cutout_compare.py --force-heights-kpc -1 -0.5 0 0.5 1`
with the usual snapshot and ring arguments. The example heights are
illustrative. With a gas view, specify the symmetric slab via heights_kpc
in the view instead. The single-cutout tool `rar_zoom_source.py` takes
`--heights-kpc` for either CDM or FDM. The default remains the midplane.
Choose heights resolved in all meshes and test resolution separately.
No additional Poisson solve or snapshot is needed.

At cylindrical radius R and height z > 0, subtract the Newtonian baryon
field from each model at the same points. Take E_R as the mean of the
inward radial excess above and below the plane. E_z is half the downward
excess above minus half the downward excess below. The reported polar
component is

    P = (R E_z − z E_R) / sqrt(R² + z²).

A centred spherical excess has E_R = R f and E_z = z f with a common
factor f, so P vanishes even for a cored halo. For the isolated Kuzmin
disc of scale b, let t = R² + (z+b)². The simple QUMOND solution gives

    P = (ν(GM/(a0 t)) − 1) GM R b / (t^(3/2) sqrt(R²+z²)).

The result is positive away from the axis. A uniform vertical acceleration
cancels across the two faces. Uniform in-plane acceleration averages away
over a full ring. The output stores azimuthal means and the population
standard deviation of P in m/s², indexed by positive height then radius.
The scatter describes angular structure and gives no uncertainty on the
mean. The comparison reports QUMOND minus reconstructed baryons plus CDM
at each point on the height-radius grid for the base, wider and finer
reconstructions. A common sign alone cannot establish force convergence.

The estimator probes the geometry of a residual force. Flattened haloes,
tidal fields, centring errors and errors in the baryon model can also
produce a signal. The native.off_plane table gives the same projection of the total
stored AMR field. Compare total fields for QUMOND minus native and halo
minus native, since the snapshot contains no separate baryonic force.
QUMOND minus halo cancels the common baryon term. The sign check uses
three reconstructions against both controls. A separate mask requires
disjoint leaf sets for the two faces and midplane at each radius and
excludes hits on the central leaf. Identity uses level and row across
all azimuths. No independence across radii or heights follows. Coarse
leaf sampling and differences in the force epoch can bias the native
comparison even on disjoint planes. Gas or stellar motions
would require a separate dynamical model to infer both force components.

## Can a flattened potential reproduce the polar signal?

A nonzero polar component also occurs for a flattened halo. For an
axisymmetric excess potential F(R² + z²/q²) aligned with the disc, both
force components contain the same derivative of F. At positive z define

    u = z E_R / hypot(R,z)
    v = R E_z / hypot(R,z)
    alpha = 1/q².

The polar component is v − u. The flattened model requires v = alpha u.
Here q describes equipotential surfaces. No density axis ratio is inferred.
The comparison allows a separate alpha at each R and arbitrary amplitudes
at every height. A single physical potential with fixed q obeys stronger
conditions. Even a perfect fit here need not give a positive halo density.

For at least two positive heights, polar_gap.potential_shape stores the
minimum peak absolute error in v at fixed u, in m/s², per cylindrical
radius for both reconstructed excesses. Separate fits use base, wide and
fine cutouts. The diagnostic also allows independent ranges [L,H] in u
and [B,T] in v spanning the three reconstructions at each height. For an
error tolerance e, compatibility requires a common positive alpha with

    (B_i − e)/H_i <= alpha <= (T_i + e)/L_i

at every height i. Intersection gives the exact minimum

    e_min = max(0, max_ij (B_i L_j − H_i T_j)/(L_j + H_i)).

The output records the limiting heights and feasible alpha interval at
the minimum. A nonpositive inward or restoring component leaves the
affected fit undefined. The rectangular ranges permit unphysical mixing
between reconstructions and omit errors common to all meshes. The result
is a sensitivity diagnostic. No statistical confidence or convergence
claim follows. Native total forces lack an independent baryonic
decomposition and are excluded from the shape fit.

For the Kuzmin example E_z/E_R = (z+b)/R, so q² = z/(z+b). A single
height can be mimicked exactly while two distinct heights require
different q at fixed R. A halo with varying flattening, a misaligned
disc or a tidal field can evade the constant-shape test. Compare the
same diagnostic on reconstructed CDM before interpreting any residual.

## Nested spheroidal equipotentials with variable shape

For an aligned axisymmetric excess potential, the normal to a spheroidal
level surface through (R,z) fixes q² = z E_R/(R E_z). Equatorial and polar
intercepts satisfy A² = R² + z²/q² and C² = z² + R² q². Distinct nested
surfaces must order A and C in the same direction. Reversing the order
forces a crossing even when the axis ratio changes from surface to surface.

The spheroid_nesting output searches both excess fields independently.
A pair qualifies only if independent component ranges across the three
reconstructions force strictly opposite intercept orders, with a relative
roundoff margin of 1e-12 on squared lengths. The sweep records one pair
and counts points excluded for nonpositive components. No witness can
establish a failure for arbitrary non-spheroidal potentials. Absence of
a witness cannot establish compatibility. Mesh ranges do not cover all
force errors. This is a geometric comparison of reconstructed fields.
It has no calibrated observational significance.

## Joint radial and vertical constraints on one spherical halo

The [joint fit](tools/rar_zoom_spherical.py) uses the same mirrored
forces as the polar diagnostic. For each excess field the spherical
entry reports three minimum uniform component tolerances in m/s².
The first fit uses mean midplane radial excesses. The second adds
odd vertical means. The last adds even radial means off the plane.
All means refer to accelerations after subtracting the Newtonian
baryon field. A mean over azimuth is distinct from a ring median.
Each fit permits a new profile but requires one profile across all
selected components. A radial vector at each position can still
require increasing density or different masses at equal radii.

At spherical radius s = hypot(R,z), the component projection p is
R/s or z/s for the inward and restoring directions at z > 0. In the
plane use p = 1. A measured excess g with tolerance e bounds GM
between (g−e)s²/p and (g+e)s²/p in consistent length units.
Combine constraints at identical s. Take cumulative maxima of
lower bounds including zero, then construct the upper concave hull
in s³ starting at zero mass. Every allowed enclosed mass must dominate
the hull. Piecewise constant nonnegative declining densities realize
the hull if no upper limit is exceeded. Bisection starts with the
zero halo at e = max |g|. The output gives the fitted acceleration
at each distinct spherical radius. Tolerances are deterministic and
carry no measurement uncertainty. An independent uniform-ball linear
program checks the solution on synthetic grids.

The [NGC 2403 example](results/ngc2403_excess_1748438/README.md)
uses speed intervals instead. No off-plane QUMOND measurement follows
from the spherical prediction. Compare both fields at the same points
and repeat the calculation across meshes before physical interpretation.

### NGC 2403 archived three-dimensional fields

Run provenance/tools/ngc2403_vertical.sbatch with a full commit on
Grammar after approval. The job reads the four existing 512 cubed
snapshots from runs 456162 and 457508, checks the hashes and compares
all 64 midplane speeds per field to job 1284238 within 1e-6 km/s.
The 64 kpc box differs from the 256 kpc box used for the envelope in
job 1748438. Recompute the spherical prediction from the same box.

For each SPARC radius s and z = 0.5 and 1 kpc sample at cylindrical
radius sqrt(s²−z²). Form the vertical restoring component from half
the downward force above minus half the downward force below the
disc. Take the median over 64 azimuths separately for each model,
then subtract the Newtonian baryon result. Use the same order for
the even radial component and midplane. A spherical halo adds a
constant to every azimuth on a ring, so the median shifts by exactly
the halo contribution. This estimator differs from the zoom means.

If the excess vertical and equatorial radial components differ from
a shared spherical prediction by at most e each, the absolute residual
|E_z − (z/s) E_mid| cannot exceed (1 + z/s)e. The report includes
the resulting pointwise lower bound and three joint spherical fits.
The test concerns prescribed densities only. Resolution, periodic
images, baryonic scale heights and non-spherical halo shapes require
separate controls. No additional simulation outputs are scheduled.

### Density positivity for a constant potential axis ratio

Consider an aligned axisymmetric halo potential Phi(m), with
m² = R² + alpha z², alpha = 1/q² and f = Phi'(m)/m nonnegative.
Assume complete spheroids over the sampled range. Poisson's equation gives

    4 pi G rho = (2 + alpha) f + m f' (R² + alpha² z²)/m².

The last geometric factor ranges between 1 and alpha. At the endpoint
max(1,alpha), density positivity requires m^beta f nondecreasing,
where beta = (2 + alpha)/max(1,alpha). This condition also suffices
for nonnegative density on a given shell for differentiable f >= 0.
No assumption of nonincreasing density enters. The test applies to
an isolated halo contribution, not to the periodic mean-subtracted
source in the simulation.

At equatorial radii r_i < r_j with a positive lower force L_i and
positive upper force H_j, beta must be at least

    1 + log(L_i/H_j) / log(r_j/r_i).

Take the maximum B over all pairs. B > 3 excludes all constant
shapes, B > 1 requires q² >= (B-1)/2 and B > 2 also requires
q² <= 1/(B-2). A null upper bound denotes no finite limit.
Future NGC 2403 speed fits evaluate all pairs at the spherical
tolerance and at one quoted error around the model speed.

For a numerical illustration take only the last two rings in the
[256 kpc table](results/ngc2403_external_halo_1324385/rings.csv)
at M/L 0.5. Convert the lower QUMOND speed at 19.87 kpc and upper
speed at 20.87 kpc to excess accelerations after subtracting the
squared baryon speed. At k = 0.004377 the pair gives B = 2.06796
and approximately 0.73074 <= q <= 3.83588. At k = 1 the pair gives
B = -1.45913 and no restriction. These values concern two computed
speeds and a chosen tolerance, not a measurement of halo flattening.

In the vertical and zoom diagnostics, allow one common absolute
force error per component and intersect the midplane bounds with
q² = z E_R / (R E_z) at each sampled location. The error floor
uses independent intervals for the two components and ignores
amplitude consistency between different locations off the plane.
It is a necessary bound, not a reconstructed physical potential.
It does not exclude a halo with changing shape. The idealized
constant-density and power-law tests include the familiar limit
q >= 1/sqrt(2) for a flat equatorial rotation curve.

### Amplitude consistency at fixed potential shape

For q = 0.70, 0.85, 1.00 and 1.20 the joint diagnostic also fits
all components at once. These examples carry no prior weights.
For each q, write u = m^beta f. Each predicted excess component
equals c u, with c given by r, R or alpha z divided by m^beta for
equatorial, off-plane radial or restoring force respectively.
At tolerance e each target g requires (g-e)/c <= u <= (g+e)/c.
Merge lower bounds at equal m and take the running maximum starting
at zero. The result is the least allowed nondecreasing u, so any
upper-bound violation rules out the trial tolerance. Bisection gives
the minimum uniform absolute component error to numerical precision.
The saved equatorial acceleration at each knot is u m^(1-beta).
Matched spherical samples retain their common radius exactly at q=1.

A linear interpolant in u with constant f inside the first knot
and constant u beyond the last has nonnegative Poisson density
almost everywhere and continuous forces. The local construction
does not guarantee finite total mass or dynamical equilibrium.
At q=1 density may rise outward, unlike the stricter spherical fit.
The best of four fits gives an upper bound on the optimum over
all q. Failure at four q values cannot exclude intermediate shapes.
The relaxed floor remains a lower bound on the same optimum.

In synthetic units take equatorial acceleration 5 at r=5 and
components (6,8) at (R,z)=(3,4). Both directions allow q=1.
The common amplitude f=13/9 minimizes the largest component
error at 20/9. No observed galaxy enters this example.

### NGC 2403 vertical grid sensitivity

After the archived field check, ngc2403_vertical_grids.sbatch can
reconstruct the two static FR02 sources on Grammar with 8 CPUs,
48 GiB and a four hour limit. No snapshots or backups are requested.
The runner writes two JSON tables plus input hashes and provenance.
At fixed stellar M/L, compare box widths 64, 128 and 256 kpc at
0.125 kpc spacing, then 64 and 128 kpc at 0.0625 kpc spacing.
Grid indices follow GRIDS in the script and grid_order in each table.
Each solve must reproduce the independent midplane interpolation.
The 64 kpc baseline must also reproduce both archived speed columns.

At each spherical radius s and height z, let p=z/s and take the
range of each excess component across the grids independently.
The interval [min E_z - p max E_mid, max E_z - p min E_mid]
contains all sampled vertical residuals. Its distance from zero
divided by 1+p bounds the component error from below for a sphere
even after independent variation within the ranges. A positive
floor is conditional on the sampled grids. The ranges are neither
continuum error estimates nor observational confidence intervals.
Compare the 64 kpc baseline with the archived vertical fields before
interpreting box or spacing changes. A difference between matched
medians alone cannot establish a cosmological model preference.

The grid runner requires the full revision followed by the job ID
of a successful ngc2403_vertical.sbatch run at the same revision.
The runner copies and verifies the archived sample table and checks
the four snapshot digests against RUNS. Both 64 kpc baselines must
pass before any larger solve. For Newtonian and QUMOND fields
separately, compare 64 midplane values and the radial and restoring
components at 64 radii and two heights. The maximum absolute
difference allowed per component is 1e-18 m/s². This numerical
replication tolerance is about 8e-9 of a0. It is a prospective
check on two implementations of the same discrete operators.
It does not estimate truncation error or AMR accuracy. Failure
requires investigation before any interpretation of grid trends.
The comparison uses ring medians and cannot test azimuthal modes.

### Excess ranges and flattened haloes

For each M/L separately, shape_ranges allows every component of
the QUMOND excess to vary independently between the smallest L
and largest U across the five grids. Independent intervals include
combinations absent from every actual solution, weakening any
exclusion. For fixed Q, replace the target on the lower side of
the amplitude inequality by L_i and on the upper side by U_j.
The minimum extra uniform error is exactly the maximum of zero,
all -U_j and (c_j L_i - c_i U_j)/(c_i+c_j) over m_i <= m_j.
For a positive optimum the output identifies one limiting pair
or a single negative upper limit. Grid indices are zero based in
grid_order. R is cylindrical radius and m is equatorial intercept.

The separate component_error_floor_m_s2 applies across all constant
positive Q. Intersect the equatorial Poisson bounds with the direction
intervals from (L_R-e,U_z+e) and (U_R+e,L_z-e), retaining nonnegative
components and relaxing off-plane amplitude consistency. The reported
q interval belongs to the relaxed tolerance, not to a confidence
region. A zero lower bound is inconclusive. Neither a positive floor
nor the individual fixed-Q errors exclude a halo with variable shape.
All results remain conditional on the adopted mass distribution and
on treating the sampled grid ranges as the allowed numerical variation.

### Variable potential flattening on matched spheres

For a centred axisymmetric halo with coaxial spheroidal equipotentials,
allow a different axis ratio on every surface. For each off-plane
position use R = sqrt(s²-z²), not the equatorial ring radius s.
Positive inward and restoring excesses x and y fix q² = zx/(Ry).
The squared equatorial and polar intercepts are R²+z²/q² and
z²+R²q². A pair with opposite strict orderings of the two intercepts
requires crossing surfaces. Use the full independent component ranges
over grids for each stellar normalization. Drop any position whose
component lower bound reaches zero and report the omission count.

The spheroid_nesting output gives an example pair at zero extra
error. Widen every component interval on both sides by the same
absolute acceleration. Widening can only remove a guaranteed crossing.
Bisection brackets the disappearance of the last certified pair.
The lower endpoint extra_error_floor_m_s2 retains a witness when
positive. The upper endpoint first_unresolved_m_s2 is not evidence
for a feasible potential. A zero floor is inconclusive.

The test applies to the sampled excess directions. Interpretation
requires a converged field and a credible baryon model. Triaxial,
misaligned or non-spheroidal haloes fall outside the tested family.
The synthetic Kuzmin direction check scales the two vectors to
(1,2) and (2,1.25) at (1,1) and (2,0.25). With equal absolute
component tolerance e, equatorial contact occurs at the positive
root of 28e²+65e-21=0 before the polar intervals touch.

### Frozen NGC 2403 bend pair

[Grammar 1748438](results/ngc2403_excess_1748438/README.md) identified
only the 1.47 and 2.37 kpc centres at 0.05 dex across four stellar
normalizations. The common stride of four fixes the two triplets at
(1.06, 1.47, 1.87) and (1.97, 2.37, 2.78) kpc.

The archived [box sequence](results/ngc2403_fr02_boxes_20261118/box_size/rings.csv)
already bounds the centre ratio at fixed 0.125 kpc cell width.
For the vqumond rows at 64, 96, 128, 192 and 256 kpc, the gbar_m_s2
column gives the following outward-rounded intervals in 1e-11 m/s².

| M/L | Inner | Outer |
| --- | --- | --- |
| 0.5 | 8.5530 to 8.5561 | 7.7374 to 7.7425 |
| 0.7 | 11.9535 to 11.9573 | 10.8067 to 10.8128 |

Even dividing the smallest outer by the largest inner value within
each row gives more than 0.90. The reverse extremes give less than
0.91. The absolute log mismatch therefore lies between 0.0409 and
0.0458 dex. The pair passes 0.05 dex and fails 0.03 dex throughout
the two sampled box sequences. No inference about finer cells follows.

The vertical grid runner retains the same pair even if the finer
mesh fails a cut. frozen_bends records the eligibility flags separately
from the retrospective contrast. At each fixed M/L, apply the balanced
six-ring weights to log acceleration. Compare QUMOND with all nine
photometric NFW scenarios at 3.16 Mpc. Keep one halo and one grid
per six-ring curve. The matched gap uses common numerical settings
and the crossed gap permits different settings between models. The
predictions use no velocity selection. NGC 2403 remains a pilot and
the prescribed haloes do not represent a cosmological zoom sample.

### Six-ring SPARC comparison without new field solves

ngc2403_bend_data.sbatch takes one full revision and reads the two
tables from job 1324385 after checksum verification. Compare the
same measured bend to the four archived QUMOND predictions and
nine halo choices per M/L. Require identical measured inputs and
check the nominal halo against the archived speeds. The runner uses
one CPU and 1 GiB for up to five minutes. No field snapshots are read
or written. The resulting bends.json retains every scenario.

For each signed difference d between prediction and measurement,
vary the six speeds by at most k times each quoted error. Monotonicity
sets the extremal perturbation at ring i to sign(d w_i) k sigma_i.
Invert the logarithmic response by bisection up to the first vanishing
speed. The smallest common fractional bound is tanh(|d| ln(10)/8).
Both metrics concern a single contrast and permit independent ring
adjustments. Neither measures a fit to six separate speeds.

The linearized contributions have lengths a_i = |2 w_i sigma_i /
(V_i ln 10)|. For marginal errors alone the standard deviation can
range from max(0,2 max(a_i) - sum(a_i)) to sum(a_i) by the polygon
inequality applied to a Gram representation of the correlation matrix.
The diagonal value is a benchmark. No empirical covariance, beam
model or independent galaxy validation enters the pilot comparison.

## NGC 7793 retrospective six-ring comparison

Use ngc7793_bend_data.sbatch with the full analysis revision. The runner
reads the 25 compiled radii of Grammar 1273169 at stellar M/L 0.5 and
the archived SPARC tracer crosswalk. Reconstruct the 18 photometric
NFW curves and check the five archived outer speeds for each halo
and for QUMOND. This pilot uses the 64 kpc box and one fixed source.
The source and box differ from the NGC 2403 comparison.

Select on compiled baryonic acceleration, radial support and tracer
identity alone. Use the same speed, radius and span cuts as above and
strides 1, 2 and 4 on the compiled grid. Require one tracer throughout
the full radial span, including skipped rings. Report every qualifying
pair at 0.03 and 0.05 dex, including an empty set if necessary. The two
cuts are nested. Do not add counts across cuts. The matrix rank counts
linearly independent contrasts, not statistically independent measurements.
Use the balanced six-ring contrast and the exact marginal speed envelope.
The scan is retrospective and does not provide a validation galaxy or
a likelihood for the halo grid.

## DDO 154 angular sampling

The optional --bends argument after the revision in ddo154_reference_grid.sbatch
samples additional rings during the existing eight disc solves. Keep the
original three-ring outputs for both radius assignments. For the six-ring
test use only the original CB1989 angles converted at 4.04 Mpc. The first
ring alone falls below 1 kpc. Keep the original uniform angular spacing
on the remaining 12 rings. Apply the same tracer, speed, stride, span and
central acceleration cuts as for NGC 7793.

At each tolerance report the union count and the actual intersection of
ring identities over both gas heights and all four box and mesh choices.
Use the same measured speeds in every setting. Report the rank on the
intersection and the range of the signed QUMOND minus NFW difference for
each of 18 fixed halo assignments. An empty intersection is informative.
The two thresholds are nested. The same rotation curve supplies both
the three-ring and six-ring angular statistics. A stable sign alone
does not establish adequate numerical precision or observational power.

The 4 CPU reference runner requests 12 GiB and 30 minutes, saves no
snapshots and requires 256 MiB free. It solves the periodic field
equations using reflection symmetry. It cannot establish Fortran or
AMR convergence. The signed differences compare prescribed baryons
with photometric spherical haloes, pending live cosmological zooms.

## One speed per shared ring

The NGC 7793 scan uses the full retained pair set at each cut. DDO 154
uses the common intersection in each of the eight settings. Hold the
halo column fixed across all pairs within one comparison. Each model
and setting has a separate feasibility test. A missing pair set yields
no test. The order of the dual weights follows the retained pairs or
the common pairs respectively.

For measured speed v and quoted error e, allow the shift x in log
acceleration to range from 2 log10(1-e/v) to 2 log10(1+e/v). Let W
contain the balanced rows and d equal predicted minus observed bends.
Minimize the largest absolute component of W x - d with one x per
distinct radius. Each admissible shift gives an upper bound. Each y
with sum of absolute components at most one gives the lower bound
y dot d minus the maximum of (y W) dot x on the ring box. Compute
the maximum at the signed endpoints. Save both witnesses and reject
a bound gap above 1e-8 dex. Classify compatibility at 1e-9 dex and
leave straddling bounds unresolved. The separate floor allows different
shifts of a shared speed in different pairs and can understate the
minimum joint residual.

The box treats all combinations of quoted speed intervals as possible.
Compatibility gives no joint confidence level. Incompatibility applies
only to the specified intervals, source model and fixed geometry.
The comparison cannot estimate a covariance or rule out a gravity law.

## Precision for separating two predicted contrast vectors

For each halo column the model_contacts entry uses only the predictions
and ring weights. Let f be a common fractional bound on every measured
speed relative to the true speed under either hypothesis. In dex the
difference between two allowed log acceleration errors spans plus or
minus 2 log10((1+f)/(1-f)). Let d be the QUMOND minus NFW contrast vector.
Minimize the infinity norm of x subject to W x = d, keeping each physical
ring unique. For optimum t the two attainable sets of contrasts first
touch at f = tanh(t ln(10)/4). The output stores x and the dual
coefficients y with ||W^T y||_1 at most one and y dot d equal to t within
numerical tolerance. A single balanced contrast gives t = |d|/4.
The strongest individual threshold bounds the joint threshold from below.

This worst-case test concerns possible measurements under two fixed
predictions. It uses neither observed residuals nor an error distribution.
Below contact, exact predictions have disjoint sets under the assumed
bounds. Above contact some measurements remain distinguishable. Use
the smallest contact fraction over halo columns for a guarantee against
the whole discrete family at fixed source and grid. Unmodelled changes
in the mass map, geometry, beam or gravity solver can alter the threshold.

## One continuous NFW halo across all bends

The continuous_halo report brackets the minimum over halo parameters
of the maximum absolute QUMOND minus NFW contrast in dex. Use one
mass and concentration at all radii. For each photometric anchor
separately, vary log10 M200c between the archived extrema and add
an offset from -0.11 to 0.11 dex to the concentration relation at
each mass. Keep the stellar and gas forces fixed. No observed speed
enters the minimization. An empty selection gives no constraint.

Write F(x) = ln(1+x) - x/(1+x), S(x) = d ln F/d ln x and x = c r/R200c.
S decreases from 2 to 0 because d ln S/d ln x = 2/(1+x) - S < 0.
The inequality follows by differentiating x²/[2(1+x)] - F(x), zero
at x=0 and increasing for positive x. Inside R200c, T = S(x)-S(c)
is positive. The log slopes of the dark speed squared in log mass
and concentration offset are 1-S(x)/3 + alpha T and T respectively,
where alpha is the log slope of the fiducial concentration. Both
slopes are positive for -0.11 <= alpha < 0. Multiply by the local dark
fraction of total speed squared to obtain slopes of log total acceleration.

On each of 128 by 128 parameter cells, bound the dark fraction from
opposite corners and S(x), S(c) from the other two corners. Project
the slope intervals through each signed row of W. Every point has a
corner within half a cell along both axes. Subtract the maximum change
from each absolute corner gap before taking the maximum across bends
and the minimum across corners and cells. The smallest sampled maximum
gives the upper bound and a reproducible witness. The lower bound
includes a 1e-12 dex numerical allowance, without directed rounding.
A zero lower bound leaves equality unresolved. Opposite signs at two
sample points establish an individual crossing by continuity but do
not imply a common crossing. A positive lower bound is conditional on
the input fields and does not include observational or grid errors.

## Astra 6.3 review of the continuous comparison, 15 December 2026

Review baseline 94729a2 and manuscript 415abd6. Astra confirmed the
fixed-map single-contrast crossing and shared-ring error construction.
The minimum maximum bend discrepancy divided by four bounds the joint
log error threshold only from below. Small bend discrepancies at a
sampled halo alone cannot establish simultaneous overlap.

The speed_contact calculation now solves the shared-ring problem at
one sampled halo minimizing the maximum bend gap. The resulting ring
shifts give an upper bound on the minimum contact fraction over the
continuous family. The same dual y is feasible everywhere because W
is fixed. For each nearby corner gap d and componentwise variation e,
abs(y dot d) minus abs(y) dot e bounds the required log error from below.
Take the larger of this bound and the individual row bounds before
minimizing over corners and cells. Convert both bounds with the same
monotone tanh map. A sign change makes both bounds zero for a single
contrast only. The sampled witness remains available separately.

Compare with the identity matrix on the union of the used rings.
For fixed speeds Q and H the full-vector threshold is the maximum
of abs(Q-H)/(Q+H). Every shift matching the full vector also matches
all bends. Both tests use the same halo domain but can attain their
minima at different haloes. The strict_information_loss flag requires
the upper bend threshold below the lower full-speed threshold. A false
flag does not imply equality. All fractions are dimensionless. The
numerical bounds assume fixed source and geometry and are not power
estimates or formal floating-point certificates.

Before unblinding, Astra recommends comparing both statistics with
the same covariance, beam, geometry and source uncertainties including
force convergence. A surviving overlap motivates an independent force
component or an external halo constraint. No pilot result for spherical
NFW haloes establishes a limit for the full Lambda CDM population.

## Conditional distances with correlated rings

The two pilot runners supply sensitivity scenarios for the same
continuous halo domain. Neither archive supplies a measured covariance.
At fixed radii propagate the tabulated speed errors to first order
with sigma_i = 2 e_i / (V_i ln 10) in dex. The diagonal case and an
illustrative exponential correlation exp(-|R_i-R_j| / 1 kpc) preserve
the same marginal variances. The 1 kpc length is an assumption. No
beam measurement, covariance estimation or deprojection fit enters
these scenarios. The continuous function also accepts an externally
supplied positive definite covariance in dex squared on the full input
ring grid in radius order.

Restrict to rings used by the retained contrasts before whitening.
For a covariance L Lᵀ, compare the log acceleration vectors using
L inverse, adjacent differences with propagated covariance, and
balanced bends with propagated covariance. The adjacent differences
span all shapes modulo a constant log acceleration, equivalent to
profiling one unconstrained common speed multiplier. No fitted
multiplier changes the mass map. The SVD retains the row space of
each operator times L, including overlapping contrasts only once.
At fixed halo the distances must satisfy full >= free_scale >= bends.
A loss from full to free_scale measures sensitivity to normalization.
A further loss measures discarded shape information.

For each transform and covariance minimize the Euclidean norm in
whitened coordinates over the common halo domain. Project the cell
derivative intervals through the transform. Subtract the resulting
variation from each absolute corner component, truncate at zero and
take the Euclidean norm for a lower bound. The smallest sampled norm
supplies an upper bound and an example halo. Different statistics may
select different haloes. The dimensionless conditional_distances are
neither measured significance levels nor classification rates. The
original speed interval analysis retains the nonlinear log endpoints.

## DDO 154 pressure support on the frozen angular pairs

The archived 1749625 radius array starts at 60 arcsec (1.175 kpc).
The 30 arcsec ring alone falls below 1 kpc. The earlier count of eleven
in the design note was a transcription error. No selection changes.

Use ddo154_pressure_bends.sbatch with the full revision. Reuse both
contrasts at 0.05 dex and retain the empty result at 0.03 dex. The seven
rings from 120 to 300 arcsec in steps of 30 arcsec coincide with native
Iorio et al. samples. Convert angles at 4.04 Mpc without interpolation.
Keep the two weight vectors, eight source and grid combinations and
18 discrete halo assignments from Grammar 1749625. Verify the archived
CB1989 joint minima and halo feasibility before accepting the output.

Compare gravity to the Iorio circular speeds with published circular
speed errors. Rotation speeds alone omit pressure support. Report the
change in measured contrasts from rotation to circular speeds within
the same reduction. Repeat with the circular speed errors on rotation
speeds to separate changes in the central values from changes in the
absolute error widths. Apply the CB1989 error widths to the circular
speeds as a separate sensitivity test. Mixed errors have no statistical
interpretation. The Iorio gas and kinematic profiles share a cube.
A difference between CB1989 and Iorio cannot be attributed solely to
pressure. No case measures a rejection probability.

The job uses one CPU and 1 GiB for up to five minutes, reserves 16 MiB
free, writes small tables only and does not launch a gravity solver.

## DDO 154 vertical equilibrium diagnostic

Use ddo154_vertical.sbatch with a full revision. The runner solves
the same eight periodic fields as 1749625, checks both midplane speed
triplets against fields.json and retains only small tables. It requests
four CPUs, 12 GiB and 30 minutes with a 256 MiB free space check.
No snapshots or backups. The seven cylindrical radii correspond to
120 through 300 arcsec in steps of 30 arcsec at 4.04 Mpc.

Let K be the upward derivative of potential at positive height.
Assume a steady symmetric gas layer, negligible tilt stress and no
external surface pressure. Multiplying dP/dz = -rho K by z and
integrating over the column gives integral(P dz) = integral(rho z K dz)
when z P vanishes at the boundaries. For gas density proportional
to exp(-|z|/h), the required mass-weighted mean square support speed
is the integral of z K exp(-z/h) dz/h from zero to infinity.
No constant dispersion with height is required. The calculation
truncates at 16h and reports the change from 12h. A small change tests
the sampled tail only. The coarse grid underresolves the 0.20 kpc layer.

At each fixed cylindrical radius use the azimuthal mean over 64
directions. Reflect the potential across the coordinate planes before
taking a fourth-order derivative. Interpolate the signed force linearly
and integrate with six Gaussian nodes per vertical interval split at
cell centres. For each spherical halo add V_DM(s)^2 z/s^2 at spherical
radius s = sqrt(R^2+z^2) to the baryonic derivative. QUMOND uses the
second potential directly. The baryonic derivative alone is a control.

Compare the square root with the Iorio dispersion only under isotropic
gas motions providing all vertical support. Iorio et al. section 3.2.1
fixes the fitted height to 100 pc (https://arxiv.org/pdf/1611.03865).
The reported profile shares geometry and gas data with the force model.
The comparison tests equilibrium consistency conditional on the adopted
source and reduction. Independent thickness measurements, nonthermal
support, beam effects, and flaring remain unresolved. Do not treat
agreement as evidence for a unique scale height or multiply likelihoods
for the rotation and dispersion profiles.

## Applying the observed pilot selection to zoom cutouts

Pass the same --pilot-tracers PLAN.json to rar_zoom_equal_gbar.py and
rar_zoom_pair_power.py. Both outputs record the SHA-256 of the plan.
Omitting the option retains the original unrestricted inventory.
Freeze the physical radii, tracer identity and tolerance before reading
the test velocities. For example, a synthetic plan for one HI span is

    {"radii_kpc":[1,1.4,2,3,4,6],"tracers":["HI","HI","HI","HI","HI","HI"]}

The plan must cover every radius in cutout order. Use a distinct label
for each tracer and reduction. A pair crossing a label change even on
a skipped ring is excluded. Labels describe the intended sampling,
not a simulated emission cube. Each triplet spans 0.5 to 4 physical
kpc with minimum radius 1 kpc. Require Newtonian baryonic circular
speed at least 10 km/s at every contributing ring in base, wide and
fine reconstructions. The physical cuts share the observed selector
in ngc7793_bend_data.py. Report excluded windows before mixed tracers
and then apply the central acceleration tolerance. The 0.03 and 0.05
dex pilot scans are nested. Native leaf and force checks still apply.

On the union of retained radii, full uses all log accelerations and
free_scale uses adjacent differences with propagated covariance.
The latter removes a common log speed offset. The balanced_pairs
statistic removes a quadratic trend in log radius. Check nested
distances separately for every model pair and compare lower and upper
bounds for the worst linear separation. Different force predictions
may minimize different statistics. No outputs give a detection level.
An empty selection supplies no distance. No pilot option simulates
the beam or establishes a converged hydrodynamic galaxy.

## Joint particle and force audit of a zoom snapshot

For a hydro CDM cutout supply --ic-reader DIR --r200c-kpc R --aexp A
together to rar_zoom_cutout_compare.py. Use the catalogue radius and
epoch for the same halo and snapshot. The code derives the finest CDM
mass from the hydro reader, checks domain counts by initial mass class
and compares the census with each of the three reconstructions. Budget
an additional particle pass, coarse CDM grid and Poisson solve per
reconstruction for the force diagnostic. No additional snapshots.

The million-particle target counts only finest CDM particles inside
R200c. The census reports stars separately and includes spheres at
every physical ring radius. Counts inside a sphere cannot bound
external tides. Subtract the coarse particle force at each azimuth
before taking the median. Compare the full and retained log forces,
including when the baryonic force does not admit a log RAR. A null
log shift means at least one required acceleration is nonpositive.
Check positive_baryon_force before interpreting RAR residuals.

rar_zoom_equal_gbar.py retains low-count haloes in the inventory with
an explicit target flag. Each pair carries balanced_resolution_shifts
for doubling the box, halving cell width, and dropping coarse CDM in
each case. Compare the signed projection with the sum of absolute
weighted ring changes to expose cancellations. Neither quantity is an
upper bound on the true force error. These changes do not enter pair
selection. The same evolved snapshot supplies all three reconstructions.
Independent mass and spatial resolution runs are still needed for
evolution convergence. This diagnostic does not assess gas provenance.

## Comparing independently evolved mass resolutions

Use rar_zoom_evolution.py COARSER.json FINER.json PLAN.json OUTPUT.json
on two cutouts with the joint particle audit enabled. Provide the same
physical ring grid and one tracer per sample as for --pilot-tracers.
Add tolerance_dex and nonempty strings parent_halo, phase_reference,
physics_reference and frame_rule. Cite the matched parent and the
shared large-scale phases, baryon prescriptions and centring and disc
axis definitions. Include coarser and finer objects, each with the
absolute snapshot path in snapshot, the corresponding centre in
center_box and the catalogue radius in r200c_kpc. A halo may move
and reorient. Review the actual Lagrangian match, input phases and
physics separately. The plan records declarations and checks the
snapshot and aperture metadata. File names cannot verify a match.

Require distinct IC readers, decreasing finest CDM mass, the same epoch,
physical box, reconstruction meshes and azimuth sampling. Apply the
same planned cuts independently and report the union, intersection and
jointly supported counts. Keep lost and newly selected pairs with
explicit states. Never assign a zero residual to missing measurements.
No shared usable pairs means no comparison. The width ratios refer
to the largest native leaf per ring. A finer particle mass need not
improve local spatial resolution. The counts inside R200c remain visible
even for low resolution diagnostics below the million particle target.

For each jointly supported pair, hold the balanced weights fixed.
Report finer minus coarser log force at all six rings and the resulting
change in each bend contrast. Compare the QUMOND gap with reconstructed
CDM, stored native acceleration and reconstructed CDM excluding coarse
particles. Keep all three reconstruction settings separate. The
per-ring changes can expose cancellation in the signed bend difference.
Neither a small difference nor an unchanged sign proves convergence.
Only CDM evolves in both inputs. The QUMOND calculation reuses each
evolved baryonic distribution and cannot measure MOND galaxy formation.

### Can compensating changes hide a sign reversal?

For every supported pair, rar_bends uses both evolved CDM snapshots
and the base, wide and fine reconstructions of each. Each ring residual
is log10 of the model acceleration divided by the empirical RAR at the
baryonic acceleration of the same solution. Apply the balanced row to
all six residuals. For QUMOND minus each control, first cancel the common
empirical reference at each ring. Keep QUMOND and the control on the
same input disc. Subtracting separate extrema could mix different discs.

whole_dex reports one score per solution. ring_range_dex independently
minimizes and maximizes every signed weighted term across the six
solutions before summing. The endpoint labels identify the responsible
solutions. A positive whole score at every setting can still coexist
with a negative lower endpoint if ring changes compensate. The mixed
endpoints need not correspond to a realizable galaxy. A nonpositive
force suppresses the affected comparison and identifies the missing
settings. The remaining controls retain separate reports.

For an interval excluding zero by more than 1e-13 dex, divide the
distance to zero by the sum of absolute weights to obtain
extra_log_error_to_zero_dex. The perturbation acts on each log residual
or paired log ratio. If both model accelerations vary independently
within equal log bounds, halve the ratio budget for each model.
No probability model, untested resolution or continuum limit enters
the interval. Check matched_sampling separately. Sampling requires
disjoint support, the million-particle count and sub-100 pc maximum
widths in both runs, with smaller maximum widths at every finer ring.

## Same-halo separation in the two retrospective pilots

Astra's follow-up on Table 10 identified a change of halo between the
minima. Compare the three distances at each sampled minimizing halo
before attributing separation to any part of the rotation curve.
For DDO 154 the next observational priority is independent H I data
with beam, pressure, geometry and thickness uncertainties. Neither
assumed covariance measures the actual ring correlations.

In [the continuous scan](tools/rar_continuous_halo.py), let C = LLᵀ
denote the assumed log acceleration covariance. Whiten the ring gap
with L⁻¹. Project onto the normalized L⁻¹1 direction, the row space of
WL for balanced contrasts W, and the remaining orthogonal complement.
The last space can contain short as well as long wavelength structure.
For each mass and concentration stored in conditional_distances,
same_halo_squared lists the squared lengths N², B² and R² under
normalization, bends and other_shape. Compare the full squared distance
N²+B²+R² and the free-scale squared distance B²+R² at the same halo.

For nonzero shape differences, same_halo_shape reports the largest
sampled B²/(B²+R²) and an upper estimate across the entire rectangle.
The sampled statistic skips shape powers at or below 1e-20 times
max(1,N²). For each nearest-corner region, increase the absolute bend
coordinates by their derivative envelopes and decrease the absolute
remaining coordinates by theirs, clipping at zero. Use the resulting
upper B² and lower R² in the fraction. A zero lower R² gives a
conservative ceiling of one. A vanishing shape difference has no
defined fraction. Check shape_separated for a positive lower bound.
Floating point envelopes lack directed rounding. The fraction concerns
model separation conditional on C, independent of observed fit quality.

Reproduce the original selections with ngc7793_bend_data.sbatch REV and
ddo154_reference_grid.sbatch REV --bends. The latter must regenerate
the twelve-ring fields because the archived fields.json stores only
triplets. Check both covariance scenarios and every anchor against
1749624 and 1749625 for unchanged rings, ranks and distance bounds.
Report both DDO 154 thicknesses and all four grids separately.

## DDO 154 observed profile test after the same-halo comparison

The [observed profile comparison](tools/ddo154_profile.py) uses
ddo154_reference_grid.sbatch REV --profiles. Recompute the same eight
reference fields and preserve the twelve baryon and QUMOND speeds per
setting. Verify bends.json against 1749719. Use the original seven
angles from 120 to 300 arcsec in steps of 30 arcsec at 4.04 Mpc.
Do not optimize the radius range on Iorio speeds. The stellar M/L stays
at 0.5. The two anchor prescriptions change the halo, not the disc.

Use Iorio circular speeds as the primary pressure-corrected comparison.
The published Iorio rotation speeds with the same circular log covariance
isolate the change in the speed vector. Repeat with quoted rotation
errors and show CB1989 separately. Do not pool the measurements or
apply a second pressure correction. The 15 arcsec grid supplies every
other ring. Keep published deprojection and use angles instead of
the published kpc column. Gas thickness changes the model force only.
The pressure correction and geometry remain conditional on the observed
reduction. A new tracer does not make the pilot a blind galaxy test.

Compare observed and predicted log acceleration using the full vector,
the shape after removal of a constant, and the two frozen bends. The
primary statistic is the free-scale distance. Use both assumed
covariances from the pilot. At each photometric anchor report the
nominal halo at zero offsets. Also minimize the observed NFW residual
over the original continuous domain separately for each metric. The
target argument of bound is the observed speed for the fitted NFW case.
A positive lower endpoint of fitted_nfw_minus_qumond means a smaller
QUMOND residual throughout the allowed family. A negative upper endpoint
identifies at least one closer halo. Intervals spanning zero leave the
ordering unresolved. No distance difference calibrates significance,
accounts for halo flexibility, or includes beam and geometry uncertainty.
Report sensitivity to all grids and both thicknesses. A change in ordering
requires explicit discussion before extrapolation to independent galaxies.

## NGC 7793 observed profile on the original H-alpha rings

Use ngc7793_bend_data.sbatch REV --profiles to replay 1749720 exactly
before computing residuals. Both selections must use Dicaire Table 3
H-alpha throughout the radial span. Keep the 12 rings at 0.05 dex
for comparison to the pilot table and the 11 rings at 0.03 dex for
sensitivity. The five H I rings in the parent table stay outside the
comparison. Compare SPARC with the underlying published speeds on the
same SPARC force radii. The second set tests rounding only. Each uses
the common quoted speed errors propagated at the respective speeds.
Neither the rounded measurements nor the two tolerances provide
independent replications. Use the same free-scale distance, nominal
photometric predictions and fitted halo bounds as for DDO 154.

## Finite thickness and the DDO 154 radial force

Run ddo154_vertical.sbatch REV --column for the vertical virial test
and [radial moments](tools/ddo154_column.py) in a single set of eight
solves. The job retains the same 4 CPU, 12 GiB, 30 minute envelope
without snapshots. The two heights are alternative fixed gas sources.
The three nominal predictions use QUMOND or baryons plus one of the
two photometric NFW haloes. Do not refit masses or concentration.

At each of the seven original radii, recover the median midplane
R dPhi/dR from 1749741 and the free-scale distances to both Iorio
profiles using fixed circular-speed covariance. Compare the azimuthal
mean in the plane with the median before attributing any change to
height. Next average R dPhi/dR over azimuth and height with normalized
weights proportional to exp(-abs(z)/h). Take the square root only
after averaging. At spherical radius s the dark term is
V_DM(s)^2 R^2/s^2. Split the quadrature at cell centres and compare
truncation at 12h and 16h. The midplane of the mesh lies between
two symmetric cells. Check convergence against mesh and box size.

In steady axisymmetric radial balance for isotropic gas with negligible
radial flow and tilt, the column moment equals the density-weighted
mean squared streaming speed minus R/Sigma times the radial derivative
of vertically integrated pressure. A fitted rotation speed squared
need not equal the mean squared streaming speed in the presence of
vertical shear. The reported comparison to the published circular
speed holds pressure correction and geometry fixed. No additional
pressure term is subtracted from the corrected data. The calculation
does not synthesize an H I cube, solve for a flaring layer or infer a
new pressure profile. Inspect vertical support and radial ordering
together without combining the scores as independent likelihoods.

### Sensitivity of DDO 154 shape ordering to the pressure correction

The column run also records pressure_paths for each nominal halo,
force definition and fixed circular covariance. Use the full seven
rings as the primary comparison. For each of seven omissions refit the
common log offset separately per model and take the marginal covariance
submatrix before inversion. Report all deletions, including any change
of sign. Never choose a radial cut from the deletion results.

Let y(t) be log10 of the squared speed interpolated in linear squared
speed from rotation to circular speed, with t in [0,1]. The predictions
q and n are also log10 squared speeds. The common log radius term cancels.
Write P for the inverse covariance after projecting out a constant.
The squared distance gap D_NFW^2 − D_Q^2 equals
2 (q − n)^T P [y(t) − (q + n)/2]. Positive values favour QUMOND
in shape distance. The centered ring terms split the endpoint change
by multiplying 2 P (q − n) elementwise by the mean-subtracted log
correction. Centering removes a uniform speed rescaling. The terms
depend on the full covariance and do not represent independent evidence.

The derivative of each term is proportional to b/(1+t b), where
b = (V_circ/V_rot)^2 − 1 for the corresponding ring. Bound each term
by both endpoints on each subinterval before summing. Report a unique
crossing by bisection only if the resulting derivative bounds exclude
zero throughout the interval and endpoint gaps have opposite signs.
An unresolved derivative or a near tie leaves the fraction unset.
The fraction quantifies sensitivity to the published correction.
No inference of gas pressure, corrected geometry or significance follows.

### Scientific review on 2026-12-15

The Astra review identified the conditional DDO 154 reversal as the
first observational priority. The published correction and geometry
were held fixed when changing gas thickness. Use independent H I
measurements to constrain thickness, pressure support and projection
together before interpreting a reversal. Compare out-of-sample shape
predictions with the two fitted NFW parameters accounted for. The
same seven rings under several reductions remain a single pilot galaxy.
Keep the matched gas evolution at redshift 49 in the numerical study.
Neither branch contains CDM and the input is a filtered GR seed.

### H I surface brightness before kinematic fitting

Run [ddo154_sky.sbatch](tools/ddo154_sky.sbatch) with one full revision
on Grammar. The job reads only the two LITTLE THINGS moment-zero images
and the frozen gas profiles. One CPU, 4 GiB and ten minutes are requested.
No spectra, observed velocities, new gravity fields or snapshots enter.
The [projection](tools/ddo154_sky.py) uses the same distance, radial
interpolation, taper and exponential heights as the force calculation.
Remove helium once. Convert the primary-beam corrected maps to projected
hydrogen mass per square pc using the measured beam areas.

For a plane-parallel disc, evaluate the thin column at deprojected
radius and divide by cos(i). The normalized exponential in height
projects into a convolution along the sky minor axis with scale
h sin(i). Integrate the exponential over bins, then convolve the sky
brightness with the rotated elliptical CLEAN beam. Use both 1.5 and
0.75 arcsec sampling. Compare inclinations 64 and 67.9 degrees and
fixed position angles 223.1, 226.1 and 229.1 degrees. The offsets
of three degrees are sensitivity choices, not measured uncertainties.

Keep one footprint in the 67.9 degree, PA 226.1 degree geometry for
all predictions. Use the seven 30 arcsec rings centred from 120 to
300 arcsec. Include signed intensities on the intersection of the
two valid masks. Exclude blanked pixels as established by the
[companion maps](results/ddo154_littlethings_inputs_20261202/README.md).
Report RMS at the source normalization and after a single multiplicative
fit for shape. Apply the same fitted scale to major and minor sectors
split at 45 degrees in the reference disc. Retain all 48 cases.
Do not feed fitted scales back into the gravity source.

These correlated maps share visibilities with the Iorio radial source.
Beam convolution alone omits missing spacings, masking during reduction,
warps and nonaxisymmetric gas. Residuals measure consistency with a
fixed source. They cannot independently determine thickness or select
a gravity model. The independent AH656 cube remains to be obtained.

### DDO 154 H I velocity and line width check

Run `ddo154_sky.sbatch REV --moments` to include velocities alongside
the same 48 brightness comparisons. The default still reads intensity
only. Both modes use the identical reference footprint. Preserve both
orientations of the major axis. For each sign and case subtract only
one mean velocity residual across the full footprint. Keep the offset
fixed across sectors and rings. No velocity amplitude is fitted.

Interpolate the 26 Iorio rows in angular radius using Vr for streaming
and Vd for isotropic local dispersion. Set rotation to zero at the
centre, hold the innermost dispersion constant inward and continue both
outer values through the source taper. Assume no vertical gradient.
Use the projected major-axis cosine times sin(inclination) for rotation.
Do not add the drift correction to a streaming speed.

For each sightline let M, P and Q be the projected H I columns weighted
by unity, velocity and squared velocity. Let B include the CLEAN beam
and bilinear sampling. The predicted centroid is B(P)/B(M). Split the
line variance in squared km/s into three intensity-weighted terms.

* Intrinsic dispersion contributes B(column of local variance)/B(M).
* Vertical mixing contributes B(Q - P²/M)/B(M).
* Beam and sampling contribute B(P²/M)/B(M) minus centroid squared.

Set P²/M to zero below a relative column of 1e-13 for FFT roundoff.
Report mean variances, RMS widths and RMS residuals in km/s. Count and
retain finite zero widths. Verify FITS masks, units, sky WCS and input
hashes. The comparison omits the spectral response and channel masks.
Shared data and possible residual broadening in the fitted dispersion
preclude an independent pressure measurement. No gravity ranking follows
from this reconstruction alone.

### How much of each predicted bend survives projection?

The optional `ddo154_sky.sbatch REV --response` mode includes the
moment check and adds a separate forward model of velocity centroids.
Use a 30 minute allocation for the extra convolutions. Keep the
`--moments` mode for the 10 minute reconstruction alone.

Use all twelve midplane force samples from Grammar 1749741 and the two
nominal photometric NFW anchors. Reproduce the archived fixed-scale
diagonal distances before projection. At each node use circular speed
as a control and sqrt(Vc² - Va²) as the pressure-supported streaming
speed. Va comes from the same Iorio angular row for every gravity model.
No refit of mass, inclination or drift uses the velocity pixels.

For each sky geometry form a pixel response to twelve linear basis
functions in streaming speed. Interpolate from zero speed at the centre
and hold speed constant beyond 390 arcsec. Report the mean and maximum
fraction of predicted flux from outside 60 to 390 arcsec per ring.
Use the exponential layer, beam, pixel sampling and common sky mask
from the moment check. Fit one systemic velocity and seven first
harmonics jointly in the fixed reference geometry. Apply the same
linear fit to every basis image. Store the resulting 7 by 12 matrix.
Use the common observed harmonic sign to orient all models.

For each of the 48 projections store four grids times three gravity
profiles times two pressure choices. Record velocity RMS after one
additive offset per map and the two archived bend contrasts applied
to twice the log10 observed-to-apparent speed ratio. Also report the
change from intrinsic streaming to apparent bends. Equal pixel weights
define a diagnostic only. The beam correlates residuals. The cylindrical
velocity assumption neglects vertical shear and the pressure term
is shared with the observed tracer. No independent likelihood or
cosmological halo prediction is available from this check.

### Smooth controls before interpreting DDO 154 projected bends

Astra review of cd4b20a called for an injection with zero intrinsic
bends. A velocity transfer matrix is linear in speed, whereas the
balanced bends act on log acceleration. A smooth difference can
therefore produce a projected contrast. The response mode applies
two controls without using observed speeds to select a control.

1. Fit a quadratic to twice the log10 QUMOND to NFW speed ratio in
   log10 angular radius with equal weights on all twelve nodes.
   Replace only the ratio and preserve the geometric mean speed
   pointwise. The intrinsic difference in both bends must vanish.
2. Fit each log speed separately in the same basis. Both intrinsic
   bends must vanish for each smooth speed. Record each apparent
   bend and the difference. Both controls pass through the same
   interpolation, beam, footprint and harmonic fit as the models.
   In the pressure branch smooth the streaming speeds after drift.

The bend_check section keeps 96 matched comparisons separate by beam,
geometry, height, pressure choice and nominal halo anchor. Each row
uses both sky samplings and four force grids. The reference uses
0.75 arcsec, 64 kpc and 1024 cells per side. For each bend orient the
apparent QUMOND minus NFW difference by the sign at the reference.
Subtract the larger absolute projected difference of the two controls
at each setting. Take the minimum remaining margin across eight
settings. A sign reversal fails the screen.

Require the margin to exceed the largest measured absolute shift of
the apparent difference plus 1e-11 dex for roundoff. Compare sky steps
on every grid. At fine sky sampling compare 512 to 1024 cells at
64 kpc and 64 to 128 kpc at fixed 0.125 kpc spacing. Report 256 to
512 separately. The shifts cannot bound continuum errors. A pass
only describes the named numerical settings and smooth controls.
Retain both bend components and all failed configurations.

Astra also flagged the common pressure correction and unknown channel
mask covariance. A joint observational error model still requires
thickness-dependent drift and a mock H I cube reduced like the data.
The screen cannot rank gravity models or establish detection.

### DDO 154 pressure from vertical equilibrium

[Iorio et al. (2017), equation 8 and section 7.1](https://academic.oup.com/mnras/article/466/4/4159/2712521)
use an equatorial pressure gradient with density proportional to
surface density divided by height. A radially constant height cancels
from the logarithmic derivative at fixed surface density and velocity
dispersion. The two frozen heights therefore supply no direct rescaling
of the published correction. Gravity, inferred tracer profiles and
line-of-sight mixing can still depend on height.

The optional `ddo154_vertical.sbatch REV --balance` includes the column
check and reuses all eight gravity solves. At 21 angular radii from 60
to 360 arcsec retain G = mean(R dPhi/dR) and a vertical equilibrium
estimate D = mean(z dPhi/dz), using the exponential density weights
and the existing 16h truncation. Assume stationary axisymmetric gas,
zero tilt, negligible radial flow and isotropic support. The vertical
virial estimate assumes negligible surface stress. Compare D with the
squared Iorio dispersion as separate closures for integrated pressure
P = Sigma D. Both closures use the frozen gas surface density.

For each original ring use f = (1 - x²)² on |x| < 1 and zero outside,
with x the angular offset divided by 30 or 60 arcsec. The normalized
mass measure is R Sigma f dR / M. The mean squared streaming speed
equals the mass average of G minus

    integral R (2 f + R df/dR) Sigma D dR / M.

Integration by parts removes the derivative of the stepped source.
Use linear interpolation of squared speeds and five-point Gauss
quadrature split at every density and kinematic knot. The common
density normalization cancels. Keep signed pressure terms including
outward increases of pressure. Flag nonpositive streaming estimates.
Compare to the same mass average of measured rotation squared.
Retain the published squared drift separately without adding a second
correction. All squared velocity outputs use (km/s)^2.

The windows overlap. Treat the two widths as sensitivity tests.
Vertical shear, flaring, anisotropic stress and re-estimation of the
tracer from a cube remain open. A fitted rotation squared need not
equal a column mean of streaming speed squared. Do not use the
equilibrium closure as an independent dispersion measurement.

For each width, compare the predicted squared streaming speed with
the windowed measured rotation squared y = M Vr². Use four separate
predictions from the same column gravity. Subtract zero, M Va² from
the published drift, the weak pressure term from measured dispersion,
or the weak pressure term from vertical equilibrium. Never combine
corrections. A nonpositive predicted window excludes the entire
seven-window shape comparison for that model and prescription.

Propagate the 21 rotation errors to log10(y) at first order with
J_ij = 2 M_ij Vr_j err_Vr_j / (ln(10) y_i). Use J C J^T with C
either identity or exp(-|Ri-Rj| / 1 kpc) at the adopted 4.04 Mpc.
Even the identity case retains correlations from overlapping windows.
Within each case keep the covariance fixed across all four predictions.
Remove a constant offset from each log squared speed residual by
generalized least squares. Positive NFW minus QUMOND squared distance
favours QUMOND in shape. The fitted offset applies after subtracting
pressure and does not refit the mass scale of the force solution.
Pressure, density and geometry uncertainties are held fixed. The
comparison isolates sensitivity to the adopted pressure prescription
and cannot supply a detection significance.

### DDO 154 shared velocity errors in two local contrasts

The --balance calculation also applies the two seven-ring rows W from
1749741 to differences of squared speeds in (km/s)^2. This diagnostic
retains amplitude information. Keep it separate from the logarithmic
RAR contrasts and the freely normalized shape comparison. The same
stencils on squared speeds need not suppress smooth curvature in log
acceleration. Report individual squared residuals through their signed
residuals and the unweighted sum of squared residuals across both rows.

For each native radius allow Vr and Vd to range over the tabulated
value plus or minus its quoted error. Let M and P be the mass and
pressure matrices above. Write q and n for the nominal QUMOND and
NFW model minus observed contrasts. Each loses the same perturbation

    t = W M delta(Vr²) + W P delta(Vd²).

Omit the second term for the vertical equilibrium closure. The change
in NFW minus QUMOND squared loss is -2 (n-q) dot t. Contract the two
rows before taking extrema over the original 21 radii. Each velocity
appears once and the squared speed is monotone over its positive
interval, so the endpoint sums give the exact extrema within this box.
For each closure omit the comparison if either model can reach a
nonpositive streaming speed squared in any of the seven windows.

The joint interval has units (km/s)^4. A strictly positive lower bound
favours QUMOND for this diagnostic throughout the box. A strictly
negative upper bound favours that nominal NFW halo. The box allows
arbitrary combinations of quoted deviations and carries no confidence
level. It holds the source, geometry and gravity fixed. Neither the
two contrasts nor the overlapping windows are independent samples.

### Log acceleration contrasts under the same native errors

For each admissible pair read log_acceleration under bend_loss_bounds_v4.
The nested log results use dex squared. Let N, Q and Y be the two model
streaming speeds squared and the observed rotation squared after window
averaging. At a common assigned window radius the factor 1/R cancels
from model to data ratios. Use the same two rows W as above. The loss
difference for either row or their unweighted sum is

    D = W log10(N/Q)
    S = W [log10(N/Y) + log10(Q/Y)]
    L = D dot S.

Positive L means smaller QUMOND loss. These are windowed rotation
contrasts. Relating them to circular acceleration still depends on
the pressure prescription and the mapping from gas to observed speed.

Center each native squared-speed interval at v² + e² with half-width
2ve. Expand D and S to first order there. Contract the linear part
of L before summing absolute coefficients so each native error enters
once. Bound the nonlinear remainder of each log at both ends using
[ln(1+u) - u]/ln(10) for fractional change u. The difference of two
such remainders for a common additive pressure shift t has derivative
proportional to t [1/(Q(Q+t)) - 1/(N(N+t))]. Its sign is fixed on
either side of zero over the positive domain. Absolute endpoint
maxima therefore suffice for this difference too. Apply absolute
stencil weights to the remainder bounds. Include the product of
the two full perturbation bounds in the loss enclosure.

The outer interval is conservative and uses a floating point cushion.
It need not be attainable. Evaluate the original nonlinear loss at the
nominal data, the squared-speed midpoint and two feasible points chosen
by the signs of the linear coefficients. Store the latter two profiles.
Report reversal only with opposite signs beyond roundoff at feasible
points. When the enclosure straddles zero without such evidence, leave
the ordering undetermined. The procedure assigns no probability to any
profile. The equilibrium branch holds the measured dispersion fixed.

### Can a spherical halo reproduce both column moments?

Astra's follow-up prioritizes the matched-sphere test in NGC 2403
before interpreting any dispersion prediction. The complementary
DDO 154 test uses the existing --column or --balance calculation.
At each cylindrical radius R subtract the Newtonian baryon field
from QUMOND before forming two excess moments in (km/s)^2. Let G
be the column average of R times inward radial acceleration and D
the integral of z times restoring acceleration. The positive quadrature
measure u is weights/z. Only G divides by Z = sum(u), preserving the
existing cutoff convention at 16 scale heights.

For spherical gravity set s = hypot(R,z) and F = G_Newton M(s)/s^3.
Then G = R^2 sum(u F)/Z and D = sum(u z^2 F). Nonnegative density
makes M nondecreasing. Outward nonincreasing density also makes F
nonincreasing. Weighting u by F therefore lowers the mean of z^2,
while weighting u/s^3 by M raises the corresponding mean. Hence

    l G <= D <= h G
    l = Z sum(u z^2/s^3) / (R^2 sum(u/s^3))
    h = sum(u z^2) / R^2.

At one radius a compact mass inside R and a constant density core
covering the sampled column attain the extremes. Positive mixtures
span the interval. The smallest common absolute error in G and D
allowing a nonnegative spherical pair is

    max(0, -G, -D, (l G - D)/(1+l), (D - h G)/(1+h)).

The report includes an attaining pair. For exact radial agreement
add the baryon vertical moment to both limits and take square roots.
Positive signed distance means QUMOND requires more vertical dispersion
than the upper limit. Negative G precludes exact radial agreement and
returns null. The test permits a different sphere at each radius.
Joint feasibility across radii does not follow from passing every ring.
The line-of-sight width alone cannot determine vertical dispersion.
Independent gas heights, anisotropy, nonthermal support, force convergence
and flattened haloes remain necessary controls. No cosmological exclusion
follows from rejecting a spherical halo.

### One declining spherical halo across the seven columns

The joint_sphere entry in the same DDO 154 run requires one density
profile across all radii in each grid and thickness setting. The test
first fits G alone and then fits G and D together in squared speed units.
For a uniform ball ending at a with unit interior force per radius,
F(s) = min(1,(a/s)^3). The two rows per column average R^2 F and
integrate z^2 F with the respective normalization above. Stack all G
rows followed by all D rows. Use only G rows in the radial fit.

Taking a from every distinct quadrature radius s suffices for exact
representation at the sampled points. Replace any nonnegative declining
density by the volume average in each shell between successive sampled
radii, including the central ball. The shell averages remain nonnegative
and ordered and preserve enclosed mass at each node. Exterior density
can be set to zero. Successive downward steps in shell density then
supply nonnegative coefficients for the nested balls. Conversely any
nonnegative mixture has nonincreasing density. This argument applies to
the finite quadrature and does not bound integration error between nodes.

For response matrix A and target y, minimize max |A c - y| over c >= 0.
A feasible mixture gives an upper estimate. For any row p with
p A <= 0 and sum |p| <= 1, p y gives a lower estimate by applying p
to the residual y - A c. Report both estimates, the dual weights and
the sparse ball radii and coefficients for reconstruction. The increase
in minimum error from adding D is bounded by subtracting the opposite
endpoints and clipping at zero. All errors use (km/s)^2. A positive
increase quantifies a tension between predicted moments for the adopted
source. The error metric does not use observational uncertainties.
Neither the fitted mixture nor the line width alone establishes a
dynamically realizable halo or a measured vertical force.

### Additional vertical mismatch across the DDO 154 grids

For each gas height, spherical_grid_ranges permits every one of the
seven radial and seven vertical moments to vary independently between
the minimum and maximum over the four force grids. The box includes
combinations absent from the actual predictions. Repeat the fit with
each distinct vertical quadrature at the same gas height. Keep the
heights separate because a change in gas thickness changes the source.

For a target y = (g,d) let J(y) and R(g) denote the minimum joint and
radial errors in squared speed. The quantity of interest is the minimum
of J(y) - R(g) over the box, using the same radial target in both fits.
Subtracting two independently minimized errors could compare different
targets. Solve the joint linear program with interval constraints and
retain a feasible dual vector p. For every y in the box,

    J(y) - R(g) >= p_g g + p_d d - R(g).

The radial distance is convex in g because mixtures of feasible haloes
remain feasible. The right side is therefore concave in g and linear in
d. Evaluate the least vertical term by choosing each endpoint from the
sign of its dual weight. Check at most 128 radial vertices, subtracting
the error of a feasible radial fit at each vertex. The minimum gives a
lower estimate after clipping at zero. For an upper estimate, clip the
joint fit prediction into the target box and subtract a radial dual
lower bound at exactly the clipped radial target. Retain the limiting
vertex and the clipped trial separately. A zero lower estimate does
not establish compatibility. A positive lower estimate applies only
to the sampled ranges and quadrature. No bound on continuum errors,
observational significance or departures from spherical symmetry follows.

### One pressure profile across DDO 154 grids and covariance choices

The --pressure-only option of ddo154_vertical.sbatch replays the
seven-ring midplane profiles of Grammar 1749741. Request one CPU,
2 GiB and five minutes with sbatch overrides. The job checks each
archived shape distance and writes vertical.json without recomputing
the gravity field. The --column and --balance options also run this
joint comparison for each force definition.

For each fixed height, nominal halo and force definition, choose one
speed per ring between the rotation and circular endpoints. Write
V_i = Vrot_i (Vcirc_i / Vrot_i)^x_i with 0 <= x_i <= 1. These x_i
interpolate log speeds. The scalar pressure_path fraction instead
interpolates squared speeds. Free ring fractions allow the entire
endpoint box, including profiles that may violate gas equilibrium.

Each of four grids and two covariance choices gives one affine gap
D_NFW² minus D_Q² = b_j + M_j x after removing a common normalization.
Use the uncentered ring shifts in M because each x_i can vary separately.
For each target model orient the sign to favour that model, maximize
the minimum of the eight signed gaps, then check the resulting profile
by recomputing every shape distance. A convex combination of rows
with weights w gives the upper bound w·b + sum(max(w M,0)).
Store those weights and the feasible profile. A positive lower bound
beyond tolerance shows attainability. A negative upper bound excludes
simultaneous preference in the box. Near ties remain unresolved.
The two optimizations may use different profiles. The eight constraints
share data and carry no significance or model probabilities.

### Which components change the observed shape ordering?

For each nominal halo and covariance in joint_pressure, use the archived
two balanced contrasts W without selecting new rings. The signed gap
is always squared NFW distance minus squared QUMOND distance in the
component tables, including the profile optimized in favour of NFW.
Positive terms favour QUMOND. Opposing contributions can cancel, so
fractions of the net gap are unstable near a tie.

Let L be the Cholesky factor of the log acceleration covariance and x
the standardized log radius. Orthogonalize the whitened columns for
1, x and x² in that order. The two rows of W L annihilate these columns
because W annihilates all three unwhitened polynomials. Project out
the constant and retain the tilt, incremental curvature, two-dimensional
bend space and two-dimensional remainder. The remainder can contain
other local structure. These components use the same fixed halo.
None corresponds to a separate fit of its mass or concentration.

Each block A acts on log squared speed residuals after whitening has
been included in A. The common radius term cancels. The block contributes
the difference of squared norms for the two models. Its coefficient for
the log correction in each ring is the matching element of
2 Aᵀ A log10(V_Q² / V_NFW²). The four block contributions must recover
the full shape gap and every ring coefficient. Check the bends separately
with covariance W C Wᵀ. The optimized profiles target the full shape
ordering, so their component values describe that same shared profile.
They do not optimize the bend ordering or assign independent probabilities.

### DDO 154 bend ordering under correlated errors and partial pressure support

The two original contrasts span a two-dimensional space on seven
rings. For each nominal halo define B as the squared NFW distance
minus the squared QUMOND distance in the two contrasts. Interpolate
the log accelerations as y + x δ from rotation (x = 0) to circular
speeds (x = 1). Keep one fraction x at every ring. Use the circular
covariances throughout, with Σ(t) = (1 − t) Σ₀ + t Σ₁ between the
diagonal and exponential cases. The projected matrix C(t) = W Σ(t) Wᵀ
is positive definite. The common quadratic term in the data cancels.
Each entry of adj C(t) is affine in t. Hence det C(t) times B(x,t)
is affine in each variable separately. Equal strict signs at both
covariance endpoints give the same sign at every intermediate t for
fixed x. The argument requires two contrasts and fixed predictions.
Interpolating distances directly would give a different result.

For the SPARC nominal halo at h = 0.65 kpc, the [archived distances](results/ddo154_force_grid_1749741/summary.csv)
give the following x at equal bend distance. Use the bends rows for
rotation_fixed_cov and circular. At each covariance endpoint take
B(0) / [B(0) − B(1)] after squaring the two distances separately.

| Box (kpc) | Cells per side | Independent errors | Exponential errors |
| ---: | ---: | ---: | ---: |
| 64 | 256 | 0.71977 | 0.49477 |
| 64 | 512 | 0.75056 | 0.54655 |
| 64 | 1024 | 0.84862 | 0.61878 |
| 128 | 1024 | 0.70533 | 0.50250 |

Every row favours NFW at x = 0 and QUMOND at x = 1. Below the
smallest crossing all four grids and every mixture favour NFW.
Above the largest crossing all favour QUMOND. At h = 0.20 kpc both
nominal haloes give smaller bend distances for all x and t on all
four grids. The interpolation describes sensitivity to the published
correction. The fraction x does not measure a gas pressure fraction.

The [covariance calculation](tools/ddo154_mixture.py) also treats
the six shape coordinates and the four remaining coordinates after
orthogonal removal of the bends. The --pressure-only runner checks
both archived shape and bend distances before analysing the
covariance mixtures. [Grammar 1751158](results/ddo154_pressure_1751158/)
completed all three comparisons with the archived fields.

For projected covariance endpoints C₀ and C₁, whiten by C₀ and
diagonalize the whitened C₁ with eigenvalues μᵢ. Each squared distance
difference becomes a sum of terms with denominators 1 − t + t μᵢ.
Multiplication by the product of all denominators gives a polynomial
of degree at most rank minus one. Subtract the bend gap from the
shape gap over the common positive denominator to get degree at most
seven for the remaining shape coordinates. The coefficients are
affine in x. Direct solves check the signed gaps at t = 0, 1/2, and 1.

In covariance_mixture, coefficients follow the grids order and then
Bernstein index, with the two x endpoints in the last dimension.
The reported intervals require signed numerators above 1e−10 after
scaling each determinant by the determinant at t = 0. For the higher
ranks, subdivide [0,1] into 64 segments. All Bernstein coefficients
above the margin suffice for strict preference. The segment endpoints
alone give necessary conditions. Limiting indices identify the grid,
segment, and coefficient within the tested set, all counted from zero.
An empty sufficient interval with a nonempty necessary interval leaves
the result unresolved. For the bends a single segment is exact.
The endpoint_crossings array reports strict reversals only, using
the unshifted numerator for the tie. No probability follows from
the intervals or the choice of covariance mixture.

### One halo for the absolute profile and the two observed bends

The --joint-halo option of ddo154_vertical.sbatch uses the archived
pressure-corrected speeds and midplane fields of Grammar 1749741.
Request one CPU, 2 GiB and five minutes. No field solve or snapshot
is required. Keep each gas thickness and photometric mass interval
separate. The diagnostic follows the observed result in Table 12 and
is retrospective.

At a fixed log halo mass and log concentration offset, take the larger
of the NFW minus QUMOND distances for the full profile and the bend
contrasts. Minimize the resulting signed excess. The full profile
retains the speed normalization and already contains the bends.
Taking a maximum imposes simultaneous inequalities without adding
the same information twice. The free-scale distance is reported at
the selected halo and does not enter the optimization.

The individual result uses one grid and one assumed covariance.
The shared result takes the maximum over all four grids and both
covariances before minimizing. A common halo must satisfy every
constraint at the same parameter values. Within each quarter of a
mass and concentration cell, reduce absolute projected residuals
at the nearest corner by the corresponding derivative envelopes
and clip at zero. Take norms, subtract the QUMOND distances and
combine constraints in the same quarter before minimizing. The
sampled upper estimate is checked by evaluating all distances at
one explicit halo. A negative upper estimate establishes strict
improvement and a positive lower estimate excludes simultaneous
parity within the adopted domain, subject to a 1e-9 tolerance and
ordinary floating point arithmetic. Intervals spanning zero remain
unresolved. The test has no probability interpretation and includes
no penalty for fitting the two halo parameters.

### Independent limits from the archived profile table

For each full-profile or bend constraint j, the archived minimum
NFW distance minus the QUMOND distance has a numerical lower estimate
L_j. The nominal NFW halo is the same at all grids and covariances
for a given photometric choice. Let U_j be the signed distance gap
at that halo. The joint minimum lies between max L_j and max U_j.
Negative separate minima alone do not imply a common solution.
The runner recomputes every nominal distance, identifies the active
archived constraints and rejects disjoint bounds.

For the corrected curve in [Grammar 1749741](results/ddo154_force_grid_1749741/summary.csv)
and the SPARC mass range, the nominal halo already satisfies both
inequalities at 0.20 kpc across all eight settings. At 0.65 kpc,
the exponential bend entry for the 128 kpc box with 1024 cells
per axis gives a lower gap of approximately +0.00338. The same
constraint on the finest grid in the 64 kpc box has a negative
upper estimate. The obstruction concerns simultaneous agreement
across numerical settings. The sign change precludes treating the
obstruction as evidence of a converged physical discrepancy.

### Joint support of the DDO 154 gas layer

The --balance run reports joint_support for each prescribed gravity
field and height. Use all 21 native Iorio radii from 60 to 360 arcsec.
Treat the published intrinsic dispersion as a proxy for a projected
local width at the tabulated mean inclination of 67.9 degrees. This
assumption requires a separate check against the data cube. Neglect
beam mixing, vertical shear, radial flow, stress tilt and flaring.
Take the two in-plane variances equal and write both as k D, where D
is the vertical second moment required by the model. Compare k = 1
with one nonnegative k shared by all radii. At k = 0 the in-plane
support vanishes, a limiting case.

With the mass and pressure operators M and P stacked for both window
half-widths, the 14 radial equations and 21 projected widths obey

    M x + k P D = M G
    width^2 = D (cos^2 i + k sin^2 i).

Here x is one nonnegative native rotation-squared profile. G denotes
the radial gravity moment. No additional drift correction enters.
Each model can choose its own feasible witness. The windows overlap
and give no independent trial count.

Minimize t >= 0 with linear programming. For each tabulated speed v
with error e, constrain its predicted square to lie between
v^2 - t e (2v-e) and v^2 + t e (2v+e). At t = 1 these are exactly
the squares of the quoted endpoints. Larger t scales squared-speed
offsets. It has no interpretation as a number of standard deviations.
Treat distances within 1e-7 of unity as boundary cases. Replay every
returned profile through both window operators and the projected
width relation. Infeasibility even with unbounded dilation can arise
from incompatible radial equations or exact zero-error entries.
Rejecting this constant-ratio closure cannot rule out a gravity law.

The variable_ratio control gives each native radius a nonnegative k_j.
Use the same profile in both sets of windows. Let u denote radial
variance, w squared projected width, and s = sin^2 i. Eliminating u
gives s M x + P w = s M G + (1-s) P D. The code checks the identity
for every feasible witness, retains nonnegative u and requires the
minimum dilation to decrease or stay fixed as constraints are removed.
At s = 0 the identity loses the radial equation, so the solver retains
the original equations. A variable ratio gives a permissive bound.
The solution need not be smooth or unique.

### Direct test of observed rotation and line widths with a declining spherical halo

The [observed spherical fit](tools/ddo154_observed_sphere.py) reads the
baryon moments from vertical.json after the --balance calculation.
The target consists of the 21 Iorio rotation speeds and 21 line widths.
The runner reuses the two sets of radial windows and the vertical
quadrature at each of the eight settings. No additional force solve or
snapshot is required. The independent output is observed_sphere.json.

Let A and Z contain the radial and vertical moments of the Newtonian
baryons and let R and D contain the responses to the nested uniform
spheres at every sampled spherical radius. One nonnegative vector c
sets the halo at all 21 rings. Write x for the rotation speed squared,
u for the in-plane variance, s for the squared sine of the inclination,
and w for the apparent line variance. Require

    M x + P u = M (A + R c)
    w = s u + (1 − s) (Z + D c).

The isotropic fit substitutes u = Z + D c. The second fit allows u
to vary independently at each radius subject to nonnegativity.
The inclination is fixed at 67.9 degrees. The implementation requires
an inclination strictly between zero and 90 degrees to keep a positive
observable response for each free variable.

Each measurement v with uncertainty e supplies one interval around
v² with lower and upper half-widths d = e (2v − e) and p = e (2v + e).
The objective minimizes a common nonnegative dilation t. After moving
the baryonic offsets to the right, the constraints take the form

    E X = g,  −t d ≤ O X − b ≤ t p,  X ≥ 0.

Here X includes c, x, and any free in-plane variances. A fitted halo and
kinematic profile provide an upper estimate. For window weights η and
native weights β, impose

    β O ≥ η E,  max(β,0) p + max(−β,0) d ≤ 1.

Then η g − β b ≤ β (O X − b) ≤ t. The code checks the sign for every
ball, including all unused radii. Separate nonnegative shifts repair
individual rotation weights and a common offset repairs the line-width
weights before normalization. The runner
replays the serialized halo and the lower bound in physical units.
Each lower estimate must also permit every available nominal NFW
witness for the same pressure assumption.

An upper estimate below 1 − 10⁻⁷ demonstrates compatibility. A lower
estimate above 1 + 10⁻⁷ excludes the sampled spherical family for the
adopted gas layer. All other cases remain unresolved. The test uses
ordinary floating point arithmetic. The nominal error intervals carry
no joint coverage guarantee. A separate halo may fit each grid and
gas height. Fitting the measured profiles does not establish equality
of the halo and QUMOND forces or a dynamical formation history.

Synthetic tests check exact one-ring limits, shared coefficients across
rings, rescaled sphere bases, and replay after deliberate perturbations.
The staged test exercises all eight settings with manufactured fields.
[Grammar 1751317](results/ddo154_balance_1751317/README.md) completed the
observed comparison using the saved columns from failed job 1751249.
With a free variance ratio at each radius, the fitted spherical family
reaches t below 0.113 for every grid and gas height. Isotropy raises
the minimum above 3.91. QUMOND and both nominal NFW models require t
above unity even with a free ratio. The flexible halo uses the observed
kinematics directly. The comparison cannot select a cosmology.

### Minimum joint gap in the DDO 154 pressure windows

The --balance output includes support_gaps for each nominal halo against
QUMOND. Fix one gas layer and the inclination. For each model separately
allow any nonnegative squared streaming speed x and radial variance u at
the 21 radii. Require M x + P u = M G across all 14 windows. Use
w = s u + (1-s) D as the projected variance. Keep QUMOND first in
each stored profile pair. Nonnegative u allows a limiting cold disc.
The profiles need not be smooth or resemble the observed central values.

For a tabulated speed or dispersion v with positive error e define
d = (v+e)^2 - (v-e)^2 = 4 v e. For the two predictions y = (x,w)
minimize max_j |y_Qj - y_Nj| / d_j over both sets of profiles. First
use x alone, then include w. The same x and u for each model enter
both window widths within a fit. The reported upper comes from direct
replay of the feasible minimizing profiles. A zero gap permits identical
observables under the assumed equations. It says nothing about agreement
with the actual galaxy. Inspect joint_support for agreement with data.

For a separate lower bound write L = [s M, P]. Any feasible difference
satisfies L (y_Q - y_N) = b with b = s M (G_Q - G_N) + (1-s) P (D_Q - D_N).
Maximize h dot b subject to sum_j d_j |(h L)_j| <= 1. The weighted
triangle inequality bounds the optimum by the joint gap. The lower
bound drops positivity and can be strictly smaller. Recompute the
normalization after combining all windows. The resulting rotation
and width weights act on native squared speeds. The signed radial
and vertical contributions sum to the lower bound up to roundoff.
A separation above one rules out two predictions in the same quoted
box. A smaller lower bound alone leaves the question open.

These are pairwise diagnostics conditional on the error scales of the
pilot, fixed tracer profile and local projection. The weights can vary
with the halo. Neither a common decision rule for the halo family nor a
probability of model selection follows from the gap.

### One pressure projection for every declining spherical halo

In --balance, spherical_support uses the 21 native radii and both
window widths. Use the same vertical quadrature and uniform balls
as sphere_basis. Stack the radial and vertical moments of each ball
in a column of B. At the sampled spherical radii a nonnegative
mixture reproduces any nonnegative nonincreasing spherical density
by matching shell averages. Each trial uses the same gas source and
baryonic force. The comparison depends on the chosen gas height,
inclination, domain, discretization and pressure assumptions.

Write T = [s M, (1-s) P] and L = [s M, P]. Let b be T applied to the
QUMOND moments minus the Newtonian baryon moments. Minimize max |z_j|
subject to T B c + L diag(d) z = b with nonnegative ball coefficients
c and interval widths d as above. The solution relaxes the requirement
of two physical profiles. To obtain an upper estimate, reconstruct the
halo from the positive coefficients and solve the full two-profile
problem at fixed halo. Retain the ball radii and force coefficients.

For the lower estimate choose a single window vector h satisfying
h T B <= 0 and sum_j d_j |(h L)_j| <= 1. The linear score h L applied
to squared rotation and projected variance cannot exceed the Newtonian
baryon score for any allowed halo. The QUMOND score exceeds the ceiling
by h b if positive. Recheck all column signs after correcting numerical
errors in the dual solution. Use zero weights for a relaxed minimum at
or below 1e-7 or if a required sign repair lacks a positive row. A zero
lower estimate leaves the separation unresolved. Neither finite
quadrature nor floating point optimization proves a continuum bound.

Report the minimum and maximum score on the observed error box by
choosing the endpoint of each native squared speed according to the
combined weight. The interval uses each measurement once. A positive
lower_minus_halo_ceiling puts the full box above the halo ceiling.
A positive qumond_minus_upper puts the QUMOND prediction above the box.
A compatible score alone cannot establish a fit to all radii. The
weights use pilot errors and the adopted baryonic distribution. No
sampling probability or independent test follows from the interval.

### A single decision threshold across force grids and heights

The --balance report evaluates common_projection separately at each gas
height across four grids and jointly across all eight settings. Each
frozen row reuses one setting's original window weights without fitting.
The order follows settings. Any positive response to a uniform ball
in any setting removes the finite halo ceiling for the unbounded mass
family. A null gap in a frozen row denotes loss of the bound.

The joint optimization chooses one set of weights h. Require h T B_j
to be nonpositive for every ball in every setting j and retain the
normalization sum d |h L| <= 1. The shared projected gap is the minimum
QUMOND score minus the maximum Newtonian baryon score. The two extrema
may occur at different heights and resolutions. Positive gaps within
each setting do not imply a common threshold.

To obtain the relaxed optimum minimize max |z| subject to

    sum_j T B_j c_j + L diag(d) z = sum_i p_i T Q_i - sum_j r_j T b_j.

Q_i and b_j contain full QUMOND and baryonic gravity moments. Each
coefficient c is nonnegative. The p and r vectors lie on separate
probability simplices. The mixtures describe convex hulls in observable
space and have no interpretation as physical discs or probabilities
of the settings. Equality multipliers yield candidate window weights.
Recheck the sign on every ball and the error normalization. Retain the
largest verified gap among the repaired candidate, frozen candidates
and zero. Return a midpoint only for a gap above 1e-7. No separation
by a common linear score leaves other observables and nonlinear
decision rules open. The observed interval uses the same 21 rings
once. The eight settings do not supply independent measurements.

### DDO 154 sensitivity to narrower measurement intervals

In each common_projection group, precision holds the observed centres,
gravity solutions, score normalization and window weights fixed. Scale
the quoted errors by a retained fraction t in [0,1] for both profiles,
rotation alone or dispersion alone. Leave unselected errors unchanged.
For each combined native weight c, sum the lesser and greater endpoints
of c (v +/- t e)^2 separately. Negative weights reverse the endpoints.
The interval expands monotonically because every speed exceeds its error.

Only use scores with a verified common gap above 1e-7. Search the
millionth grid by bisection for the first fraction admitting any discrete
QUMOND prediction and the last fraction keeping the entire interval
above the halo ceiling. Apply the same 1e-7 tolerance to both tests.
The inclusive range requires both conditions. A lower endpoint above
zero means further shrinking the errors can also lose every QUMOND
prediction. Index lists refer to the local group order, starting at zero.
An empty grid range does not exclude a narrower continuous range.

The grid spacing controls numerical reporting only. The calculation
tests sensitivity at fixed measured centres and fixed geometry. Future
centres, calibration offsets, covariance and beam effects may change.
No exposure time, significance or optimal observing strategy follows.

### Transfer of signed pilot locations to projected zoom profiles

The zoom and observed pilot use the same bend_labels function. Keep the
original baryon-selected pairs. For each force profile and projected
first harmonic, report the unscaled inner and outer chord residuals I
and O in dex. The signs of I+O and I-O determine the dominant radius
and direction as in tools/rar_bend_location.md. A common rotation
reversal leaves squared gas speed unchanged. Missing or inconsistent
rotation withholds the corresponding projected label.

For each of the two signed tests, the positive chord weights sum to
two and the negative weights to minus two. Under independent fractional
speed shifts bounded by f, the maximum movement in either direction
is 4 log10((1+f)/(1-f)). Thus fractional_speed_to_tie equals

    tanh(ln(10) min(|I+O|, |I-O|) / 8).

A numerical tie within 1e-12 dex returns zero. For force profiles the
bound refers to equivalent circular speeds. For projected profiles the
bound applies after extraction of the first harmonic. A shared scale
change cancels. The rectangular perturbations need no probability law.

For each stage separately, stable_projected_locations requires agreement
across base, wide and fine and across both angular samplings when present.
The smallest speed margin gives the distance to losing unanimity.
Unanimity does not require agreement between stages. Compare point,
beam and slab labels to detect a displaced or reversed feature.
Native support, particle count and radial force convergence still need
separate checks. Gas traces the CDM calculation only. No independent
QUMOND hydrodynamic velocity field follows from the projection.

### Separating tracer calibration from zoom profile shape

With --pilot-tracers, the [power analysis](tools/rar_zoom_pair_power.py)
also reports tracer_profile on the same union of supported rings.
Pair selection excludes mixed tracers within a contrast. Separate
contrasts can still sample different tracers. A relative speed calibration
between HI and H-alpha then survives one common normalization. Compare
free_scale to tracer_profile.shape to check sensitivity to one free
multiplicative speed factor per tracer and reduction label. Fix labels
before reading the velocities. A single label reproduces free_scale.

Write the covariance as L L^T. In whitened log acceleration coordinates,
remove the span of L^-1 N, where N has one indicator column per retained
label. Every balanced row W obeys W N = 0. The rows of W L therefore
remain after the removal. Construct an orthonormal basis for the remaining
space outside the offsets and bends. Report the common linear statistic
for that space as outside_bends. Keep the same covariance and analyze the
same rings after removing coarse CDM contributions when available.

The same_pair_squared arrays use qumond_order for rows and control_order
for columns. At every pair, offsets plus shape gives the full squared
distance. The bend and outside_bends contributions sum to shape. A null
bend_share indicates unresolved shape after removing calibration. Avoid
dividing separately optimized worst-case gaps. Distinct model pairs can
set the two minima. The controls describe force reconstructions of a
single snapshot and do not increase the galaxy count. The complement
can contain both smooth and localized differences. The calculation
assumes fixed log offsets and cannot remove a radial warp.

[Synthetic checks](../tests/test_zoom_tracer_shape.py) cover opposite
tracer offsets, a correlated covariance checked by independent generalized
least squares, coarse CDM exclusion and an unused ring between tracers.

### Following the same rings through projection

With pilot tracers and first-harmonic profiles, tracer_profile.projection
follows each force case from median radial gravity to the point, beam and
optional finite-thickness slab estimates. Differences of log acceleration
at fixed radius use twice the difference of log10 absolute fitted speeds.
A consistently negative gas rotation convention is allowed. Missing speeds,
zeros or sign reversals remove the affected comparisons without changing
the selected rings. Octants and the full angular grid sample the same disc.

All stages use the original log-acceleration covariance and the same
tracer offsets, balanced bends and orthogonal complement. This measures
sensitivity at fixed weights. It does not estimate the noise after beam
convolution. For transformed differences a and b at successive stages,
signed_parallel_shift is the projection of b − a onto the unit vector
along a. perpendicular_shift measures the remaining length. Directions
are undefined for negligible norms. replace_native_with_gas compares
QUMOND minus native gravity with QUMOND minus gas at the same stage.
The slab also changes vertical weighting. The gas comes from the CDM
calculation and supplies neither an evolved QUMOND velocity field nor
a tracer-specific emission model.

### Restoring uncorrected rotation over a radial interval

For each joint_pressure comparison, restore_rotation replaces circular
speeds with measured rotation speeds in each of the 28 contiguous intervals
of the seven ordered rings. All seven data points, the circular covariance
and halo parameters stay fixed. Refit the common normalization separately
for each model. Check the resulting squared NFW minus QUMOND distance
against the fully corrected gap minus the sum of the uncentered shifts in
that interval. The gap2 array follows grid_covariance order.

A reversal requires opposite signs before and after substitution with
agreement across all four grids and both covariance choices at each end.
Report the fewest rings in any such interval and all intervals, including
ties. A null minimum means either no unanimous corrected ordering or no
unanimous reversal. These substitutions isolate the correction while
retaining radial leverage. They need not be equilibrium pressure profiles
and cannot justify removing any rings or assigning a detection significance.

### Partial restoration within the same 28 intervals

For a given interval, restore a common fraction t of the log speed
difference on its rings. Set V = Vcirc (Vrot/Vcirc)^t there and keep
Vcirc elsewhere. Thus t = 0 retains the full pressure correction and
t = 1 removes it locally. This fraction runs in the opposite direction
to the ring fractions in joint_pressure. It does not interpolate pressure
forces or squared speeds.

After fitting the normalization, the two quadratic data terms cancel.
Each squared distance gap therefore interpolates linearly between its
two endpoint values. For each model, require the gap oriented toward
that model to exceed the recorded tolerance in every grid and covariance
choice. Intersect the eight linear inequalities with [0,1]. A common
interval can exist even if both endpoints give mixed rankings.

Each log_restoration entry gives the bounds, inclusion flags and the
zero-based limiting rows in grid_covariance order. A null row means
the corresponding physical endpoint is included. A null entry for a
model means no common fraction meets its margin. The peak absolute
speed changes in km/s refer to the fully corrected profile and approach
the reported values at open ends. Recompute the distances at the
midpoint of every nonempty interval. These are conditional sensitivity
ranges for fixed nominal haloes, without a probability interpretation.

### Does changing the box alter the mesh response of the FR02 pair?

The five-grid vertical runner requests mesh_response at each stellar
normalization. Each entry reports the QUMOND shift, nine NFW shifts
in halo_offsets_dex order, their paired differences and six signed
ring contributions per halo. Keep each halo fixed and add the same
dark acceleration to the Newtonian baryon solution on each grid.
All entries use the frozen radii even if the baryonic cuts change.
Read passes_all before interpreting the choice of radii.

Let C(L,h) be the QUMOND minus NFW contrast for one halo, box side L
and spacing h in kpc. mesh_64 and mesh_128 give C(L,0.0625) minus
C(L,0.125). box_coarse and box_fine give C(128,h) minus C(64,h).
The interaction equals mesh_128 minus mesh_64 and also box_fine
minus box_coarse. A nonzero interaction changes the mesh response
with box size. A zero interaction across the sampled rectangle
cannot establish convergence. box_coarse_outer extends from 128
to 256 kpc only at 0.125 kpc spacing. No fine 256 kpc value follows.

The earlier standalone comparison in Grammar 1270126 uses a
30 arcsec map joined to HALOGAS at 11 to 12 kpc. The map differs
from the digitized FR02 profile of the main photometric calculation.
The 320 and 384 cell results do not supply missing grid corners.

### Replay a gravity-only forecast on projected velocities

Make the first cutout with rar_zoom_cutout_compare.py --planned-view VIEW.json.
This selects the azimuth count and heights without sampling gas velocities.
Run rar_zoom_pair_power.py with --pilot-tracers on that cutout. Archive its force_sha256, source revision, numerical
environment, error model and planned viewing geometry before inspecting
gas velocities. Repeat extraction with --gas-view VIEW.json instead of
--planned-view and pass --force-lock DIGEST to rar_zoom_pair_power.py. Keep force heights and angular sampling
unchanged. The digest covers the gravity report, noise, tracer plan and
exact fitted forecast in sorted compact JSON. It excludes both octant
records and native midplane gas. A changed fit, including numerical
roundoff, fails replay. A verified digest cannot establish when the inputs were chosen.

For planned cutouts, the digest includes the inclination, systemic velocity,
three diagnostic indices, beam covariance, azimuth sampling, heights and
radial coverage. Both stages restrict the pilot to pairs with all six rings
inside the five-sigma footprint, including the projected height excursion
when a slab is present. outside_projection counts otherwise supported pairs
excluded by this requirement. A change of coverage can change the fitted
weights relative to older unrestricted runs. Use projection_plan_verified
to distinguish a matched plan and force digest from a legacy gravity-only
check. The coverage test does not certify spatial resolution or beam
quadrature convergence.

Each frozen_scores entry applies the corresponding gravity-only ring
weights to a projected log acceleration difference. For QUMOND minus a
control, a negative score reverses the fitted direction even if the
distance is large. The scores use the forecast noise units. They are
not empirical uncertainties or detection significances. No direction
is reported when the force margin is at most 1e-10 or the rank vanishes.
Missing comparisons remain absent. Exploratory runs without a digest
have force_lock_verified set to false.

### Annular Gauss test without an assumed halo shape

For an ordinary Newtonian halo matching the full QUMOND field at
fixed baryons, the extra acceleration is g_Q minus g_b. In a periodic
volume the negative divergence equals 4 pi G times halo density minus
the same factor times the box mean halo density. An inward flux over
a closed surface measures the volume integral. No spherical or axial
symmetry of a candidate halo is needed. The target field has reflection
symmetry and uses the same fixed disc in both solves.

Use cylindrical radii 1.06 to 1.87 and 1.97 to 2.78 kpc, each at
heights 0 to 0.5 and 0.5 to 1 kpc above the plane. Let F and K denote
inward radial and downward accelerations averaged over azimuth.
For radial bounds a,b and heights l,h the inward flux divided by
2 pi equals

    integral_l^h [b F(b,z) - a F(a,z)] dz
    + integral_a^b [K(R,h) - K(R,l)] R dR.

Use arithmetic means of the signed components, never ring medians.
Evaluate eight and sixteen Gauss nodes per interval with 64 and 128
azimuths respectively. Interpolate the negative fourth-order gradient
with the same reflection and coordinate conventions as the ring test.
Difference the QUMOND and baryonic surface contributions, divide by
(b^2-a^2)(h-l)/2 and convert inverse kpc to inverse metres. The output
annular_flux has axes quadrature, radial interval, height interval and,
for the individual signed contributions, face. The shared caps cancel.
A quadratic potential with unequal Cartesian coefficients tests both
signs of the difference and a traceless tidal perturbation.

For each volume let U be the largest sampled value of 4 pi G times
the excess density contrast across grids and quadratures. A nonnegative
Newtonian halo needs a background of at least max(0,-U) in the same
units if the target contrast lies in the sampled range. A negative
contrast alone is allowed in a periodic volume. The background depends
on the box and halo mass convention. Compare each actual model with
the corresponding box before inferring an inconsistency. A positive
mean density in every volume cannot establish a matching halo.
The ranges omit continuum errors, uncertain baryons and observational
projection. The surfaces sample predicted forces away from the plane.
Agreement with a measured rotation curve alone does not constrain
the entire surface flux.

### A test independent of the uniform density background

For one box, one quadrature and one stellar normalization, compare
four annular volume means of the inferred density contrast. Subtraction
removes the same background from every pair. Suppose the azimuthal mean
of the halo density decreases or stays constant with cylindrical radius
at fixed height and with height above the plane at fixed radius. The
two upper minus lower differences and two outer minus inner differences
must all be nonpositive. The assumption permits flattening and azimuthal
structure but excludes some displaced haloes, rings and substructure.
Requiring the four inequalities on the averages alone relaxes the
pointwise conditions. The test uses the positive height side.

density_order stores the differences multiplied by 4 pi G in inverse
seconds squared. Array order is vertical at inner and outer radii,
then radial at lower and upper heights. Within one annulus each layer
has two independent radial wall means. Three downward cap means serve
both layers. One cap at the shared height must receive the same
correction on both sides. Allow all fourteen mean force corrections,
even a nonzero midplane term and corrections inconsistent with a
potential. The relaxation can only lower the necessary tolerance.

With cylindrical edges a,b and heights l,h in kpc, the four coefficients
mapping force means to a volume source are

    (-2a/(b²-a²), 2b/(b²-a²), -1/(h-l), 1/(h-l)).

Assemble the rows in A and let D form the four differences. Multiply
the reported source differences by metres per kpc to obtain d. Minimize
the largest absolute entry of u subject to d + D A u <= 0. The result
is a force in m/s². A dual witness y >= 0 gives the lower bound y d
when the sum of absolute entries of y D A is at most one. Check both
solutions. For scaling, raising each source to the maximum over all
larger radii and heights takes at most twice the largest positive
difference. The independent radial walls alone can supply the change.
Use the resulting upper bound to limit numerically irrelevant slack.

Report the minimum joint correction across the ten complete estimates.
Keep each box and quadrature together. A common background never enters
the differences. The result still depends on the sampled gravitational
fields, surface quadrature and adopted baryon distribution. No positive
floor alone rejects a cosmological halo population or establishes a
measured deviation. For equal thickness and radial width of one kpc,
a synthetic radial increase of one unit in both layers needs a uniform
correction of 1/6 in matching force units. Independent comparisons
give only 1/8 because each can spend the shared cap in a different
direction. Adding a constant to all four densities leaves both bounds
unchanged.

### Sampling sensitivity of the locked projection

Add --quadrature-check FINER.json to the verified --force-lock replay.
FINER.json is a second projected cutout from the same snapshot. Subdivide
the radial intervals, angular spacing or vertical intervals by integer
factors, preserving every original node. Adjust the triplet indices to
keep its physical radii fixed. Keep the reconstruction meshes, beam,
systemic motion, disc frame and slab extent unchanged. The check compares
native, baryon, halo and QUMOND midplane forces at shared nodes to relative
tolerance 1e-10 and absolute tolerance 1e-22 m/s².

Use the full angular sample in each run. The original selection, covariance
and gravity-only weights apply to both. For each projected gap, retain the
ring changes in dex, signed score change and sum of absolute weighted
changes. A small net change can hide cancellation. Missing speeds suppress
only affected comparisons. Recheck disjoint native cell identities for
the original pairs on the finer angular grid. A null support list means
no leaf labels were available. False entries flag loss of independent
spatial sampling and never trigger reselection.

Vary one axis at a time to localize sensitivity. A combined refinement
measures the joint change. Neither the change nor its absolute sum bounds
the remaining integration error. This test holds the force mesh fixed
and cannot certify AMR force convergence or particle resolution.

### One density contrast across all numerical settings

A positive minimum of ten separate force tolerances can arise from
different violations on different grids. For each stellar normalization
also fit a convex combination of the ten complete four-volume estimates.
One vector of weights applies to every volume. No mixing across stellar
normalizations is allowed. Minimize the common face tolerance subject
to D A u + sum_i w_i d_i <= 0, w_i >= 0 and sum_i w_i = 1, using the
same units as the individual tests. The convex hull includes each
setting, so the minimum cannot exceed the smallest separate tolerance.

The common output stores four nonnegative contrast weights y in kpc,
normalized so the sum of absolute entries of y D A is at most one.
For any admissible mixture the force tolerance must reach at least
min_i y d_i. Recompute the scores on every input and check the lower
bound against the fitted tolerance within 1e-8 times scale_m_s2.
Treat differences at the solver tolerance as unresolved. Both the
mixture weights and the scores follow grid_order then quadrature order.
A positive resolved bound identifies one combination of density
differences across the sampled settings. A vanishing bound can arise
from cancellation even if every setting fails separately. The mixture
is a numerical sensitivity test and has no interpretation as an
additional physical model or a continuum error distribution.

### Check annular faces against the archived lagRamses field

During the original four field reads, sample the full Cartesian force
on each wall and cap by trilinear interpolation. Keep the positive
height side and the signed inward flux divided by two pi. The archived
field requires no symmetry extension. Both paths use the same surface
quadrature, so agreement checks the force and interpolation paths but
cannot bound quadrature bias. The analytic quadratic test checks signs
and normalization separately.

For the 64 kpc box at 0.125 kpc spacing, divide every flux discrepancy
by the corresponding area divided by two pi. Require absolute agreement
within 1e-18 m/s² for each face at each quadrature order for Newtonian
baryons and QUMOND independently. Apply the comparison before combining
the two fields in any inference. Save the maximum absolute errors over
annuli and layers in compiled_face_max_error_m_s2 by model, order and
face (inner, outer, bottom, top). No extra snapshot pass is needed.
The check concerns the uniform reference grid only.

### Local disc inventory and the response to removing coarse CDM

For both evolved cutouts, give rar_zoom_cutout_compare.py the same
--annulus-edges-kpc and --half-height-kpc with the IC reader and
catalogue arguments. Specify one half-open annulus per force radius.
Optionally supply each run's --birth-log for the gas marker census.
The annuli use each disc's force normal. The existing spherical
apertures remain cumulative. The mass threshold for the halo continues
to use R200c.

In rar_zoom_evolution.py, disc_comparison.rings joins the two annular
inventories to the force responses by radius. Changes are finer minus
coarser. Empty particle bins have undefined coarse mass fractions.
Compare gas mass above the tracer cut only for matching cuts. This
quantity deliberately omits the level cut, which may vary between runs.
The inventories never change which pairs enter the force comparison.

For each supported pair and reconstruction, removing coarse particles
changes the QUMOND minus halo contrast by the weighted sum of
log10(g_full/g_retained) at the six radii. Check every input shift against
the stored accelerations and the sum against the two model contrasts.
coarse_removal_response gives the change in that sum across resolutions,
its signed ring contributions and their absolute sum. A zero local count
allows a nonzero force response from particles elsewhere in the cutout.
The removal holds the evolved baryons fixed. It cannot undo dynamical
effects of coarse particles during galaxy formation.

### Partial subtraction of coarse CDM forces at fixed bend weights

For each reconstructed halo keep the baseline statistic and covariance
fixed. Scale the subtracted coarse Newtonian force by one fraction t
from zero to one across all selected radii and angles. Interpolate the
signed inward force at each azimuth before taking ring medians. Gravity
is linear in the removed density at fixed baryons and fixed particle
positions. The angular median can switch ranks along the path. For
example, the samples (1,1,1,5) and (1,1,5,1) each have median one,
but halfway between the samples the median reaches two.

In frozen_partial_removal each control has a score for every QUMOND
case in qumond_order, in units of the frozen noise standard deviation
for a nonzero statistic. Divide the path into 32 intervals. Within one
interval the median of the angular minima bounds the median from below.
The median of the maxima bounds the median from above. Take logs only
for positive bounds. Minimize each signed ring contribution over the
interval bounds and sum to get a lower bound. The smallest score among
33 sampled fractions supplies an upper bound on the true minimum.
Compare both with endpoint_minimum. The native control remains fixed.
Report missing angles and failures to establish positivity explicitly.
A negative lower bound alone cannot demonstrate reversal. The path
tests sensitivity to one coarse force contribution and cannot predict
the evolved response to replacing coarse particles at higher resolution.

### Radial ordering under partial subtraction

Use frozen_partial_removal[control].ring_order to check individual
radii even if the frozen statistic gives a ring zero weight. Map
ring_index into the original radii_kpc array. For each valid ring,
qumond_comparisons follows qumond_order. The same reconstruction on
both sides isolates the effect of subtraction. Other combinations
also vary the numerical reconstruction. The native force is unchanged
and does not enter the angular interpolation.

Each gap is log10(g_Q/g_halo) in dex. gap_bounds_dex encloses the
whole path. sampled_extrema_dex gives the smallest and largest sampled
gaps in that order. sampled_extrema_removed_fraction gives the two
corresponding fractions, possibly in decreasing order. The extrema
apply to one radius at a time. Combining extrema from different radii
would generally require different removal fractions.

qumond_above and qumond_below require the full enclosure to clear
zero by 1e-12 dex. reversal_sampled requires sampled gaps of both
signs beyond that tolerance for the same pair of reconstructions.
A bound straddling zero or a sampled equality alone is unresolved.
A nonpositive or uncertified median invalidates the joint score
but does not suppress valid neighbouring diagnostics. Missing angular
samples preclude the path check. No sign result supplies a resolution
cut, measures a velocity residual or admits a ring into the selection.

### Joint sensitivity of a CDM pair to box size and grid pitch

Pass --wide-fine to rar_zoom_cutout_compare.py to add the midplane
calculation at twice the box width and half the cell spacing. The
largest grid then has 4N cells per side for a base grid of N per side.
Reserve memory accordingly. The fourth calculation reuses the same
snapshot, anchor, orientation and angles. Within the larger volume
the mass of each component must agree between resolutions.

The original three cases still select the pairs. For each selected
pair, wide_fine.matches reports whether the extra reconstruction meets
the same central baryonic acceleration tolerance. Check passes_pilot_windows
as well when using pilot cuts. A failed cut leaves the pair in the
report. Nonpositive accelerations suppress the balanced logarithmic
comparison. The fourth reconstruction supplies no additional native
AMR data, projected velocities or particle mass classification.

For the fixed six radii, apply the balanced weights to log median
inward acceleration in each reconstruction. Let G denote the QUMOND
contrast minus the baryons plus CDM contrast. The interaction is

    (G_wide_fine - G_wide) - (G_fine - G_base).

The signed contributions follow inner then outer triplet order.
Compare their absolute sum with the absolute net interaction to
identify cancellations. The FDM calculation shares the same projection
and interaction routine but requires a baryonic match in all four cases.
For comparisons across dark components use only matches common to all
four grids and check the input radii. The sign flag includes a roundoff
allowance. Neither a common sign nor a small interaction rules out a
shared bias or a large shift with one numerical parameter alone.

## Resolution sensitivity of a matched-source bend

[Matched RAR comparison](tools/rar_zoom_matched_rar.py) takes coarse
and fine force reports for each of the baryon, QUMOND and halo solves.
Use a shared prescribed baryon map and sampling frame. For each
midplane bend, inspect sampling_issues before reading the sign.
The report lists nonpositive forces, failure to shrink the maximum
leaf width, central overlap, and radial leaf reuse or unknown leaf
support by model and mesh. An empty list says nothing about the
evolved fine-particle count or the accuracy of the force solver.

The original four combinations keep one mesh per field throughout
a triplet. The nested ringwise interval allows each of the two fields
to take either measured endpoint independently at every radius.
Sum the minimum and maximum signed contributions separately over
the three radii. These extrema reproduce all 64 choices without
constructing hybrid snapshots. Use the empirical reference for a
single model residual. Cancel the shared baryonic reference before
forming the QUMOND minus halo interval.

In the [synthetic example](../tests/test_zoom_matched_rar.py) a
uniform 0.05 dex shift of the coarse QUMOND acceleration cancels
in the bend. The coherent mesh comparisons retain +0.03 dex.
The ringwise interval spans −0.02 to +0.08 dex because it also
allows nonuniform shifts. This deliberately breaks spatial
coherence. A sign change diagnoses sensitivity to that assumption.
It does not demonstrate a physical sign reversal. Neither interval
bounds the continuum error, and neither replaces independent
evolution at higher mass and spatial resolution.

### Sampled radii and the Group 434 resolution budget

For the frozen NGC 2403 pilot the nearest radii across the two
triplets are 1.87 and 1.97 kpc. Their 100 pc separation is smaller
than either bend's internal spacing. A cubic cell of width below
100/√3 ≈ 57.7 pc cannot contain samples from both rings, even at
different azimuths. This bound assumes no shorter separation across
the periodic boundary, as holds for this small disc in the parent box.
At z = 0 in the 25 Mpc/h box with h = 0.6736, levels 18, 19 and 20
give widths of about 141.6, 70.8 and 35.4 pc. Level 20 is the first
uniform mesh satisfying the orientation-independent diagonal bound.
Coarser grids can still separate the specific samples. These numbers
use the pilot radii to plan a test. Group 434 has no measured disc
radii at this stage.

For every retained pair, sampled_mesh reports the first uniform level
at which the centre and all six sampled rings occupy disjoint sets of
cells. It uses the actual cutout centre, major axis, normal and azimuth
list and the same periodic positions as the native sampler. A point
on a grid plane belongs to the cell on the positive side. Repeated
hits within one ring are allowed. Cross-angle hits between different
rings count as overlap. The search uses nested dyadic labels through
level 22. A null first_disjoint_level means unresolved within that
range. limiting_radii_kpc lists the last pairs to separate or the
pairs still sharing at level 22. Radius zero represents the centre.

The [synthetic test](../tests/test_zoom_equal_gbar.py) uses a single
positive x ray at the pilot radii. Moving the centre from half the
box by half a level-18 cell changes the level-18 overlap outcome.
The tests also compare all directions together against direct
periodic cell occupancy for twelve tilted discs. The base_disjoint
and fine_disjoint flags describe hypothetical uniform occupancy only.
They neither certify independent interpolation stencils nor replace
native_support_certified, the evolved halo census or force convergence.
They never enter the baryonic pair selection.

### Shared trilinear force nodes

The native AMR sampler reads the containing leaf. The reconstructed
FFT fields use order-one map_coordinates at cell-centred positions.
For each selected pair, force_interpolation counts shared nodes
with nonzero trilinear weight between any two rings or a ring and
the centre, across all sampled azimuths. For the optional fourth
grid this information stays within wide_fine. Missing historical
grid coordinates and spacing give a null entry.

For each ring first average its interpolation weights over all rays.
The sum of the smaller of the two mean weights at every common node
gives common_weight, between zero and one. This describes geometric
overlap before projection, centre subtraction or azimuthal medians.
All centre-subtracted measurements reuse the central force. Even
disjoint nodes can depend on shared potential differences and on
the same global Poisson solution. These weights do not estimate
covariance or certify force accuracy. Selection remains unchanged.

A force node can enter both samples if each lies within one cell
width along each coordinate from that node. A separation exceeding
twice the cell diagonal rules this out for any orientation. For
100 pc between rings this gives a conservative width below 28.9 pc
and level 21 at z = 0 for the Group 434 parent. This is a sufficient
bound for the reconstructed field only. In the synthetic diagonal
example, centring the 1.87 and 1.97 kpc sample midpoint on a level-20
force node gives one common node with weight
(1 − 50 pc / (√3 Δx))³. The aligned level-21 samples share none.
Use the actual overlap diagnostics and force changes before deciding
on additional refinement. The example does not prescribe a production
AMR level or measure the disc orientation of Group 434.
