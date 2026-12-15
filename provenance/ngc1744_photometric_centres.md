# NGC 1744 centre sensitivity from infrared light alone

The [photometry runner](tools/ngc1744_stellar_photometry.sbatch) uses
the four pinned files in [the S4G manifest](results/ngc1744_public_inputs/photometry.sha256).
The two fixed positions are the P3 light centre and the adopted H I centre.
No rotation speeds or spectral cube enter the comparison.

In each 16 arcsec annulus use identical disc offsets at both centres.
Keep a pair of reflected positions only when all contributing pixels
are valid for both positions and both centres. The smallest singular
value of the pixel to sky matrix bounds the required pixel search
radius for a given disc radius. The deprojection stretches the minor
axis, so the sky radius cannot exceed the disc radius.

For centre j define M_j as the signed mean brightness after nominal sky
subtraction and D_j as the mean absolute difference of reflected samples.
A common uniform increase s in the subtracted sky changes the asymmetry
to D_j / [2 (M_j − s)]. Use the entire interval from minus to plus the
catalogue sky error. When both denominators stay positive the sign of
the difference follows the affine expression
D_1 M_2 − D_2 M_1 + (D_2 − D_1) s.

The centres.csv output records a strict ordering only if the difference
keeps a nonzero sign throughout the interval. An interior crossing gives
the sky shift at equality. Endpoint ties and numerically ambiguous cases
remain unresolved. Any nonpositive denominator makes the comparison
unsupported over the full interval. The two rows for an annulus repeat
the same decision and represent one comparison.

The comparison measures sensitivity to a common offset only. Spatial sky
gradients, foreground subtraction, intrinsic asymmetry and differences
in interpolation can affect the result. Lower asymmetry alone does not
identify the dynamical centre. Retain both centre choices for tests of
the predicted force before examining independent velocity data.

## Separate translation, reconstruction and mass

Use the same gas gravity map, gas mass, fine tracer, heights, mesh,
sky shift, aperture, mask fill and stellar M/L throughout a comparison.
The gas origin and the sampling positions stay fixed. Use the same
resolved or circular stellar representation on both sides of each pair.

| Case | Source arguments | Stellar mass |
| --- | --- | --- |
| A | `--centre P3` | native P3 |
| B | `--centre P3 --aligned` | native P3 |
| C | `--centre HI --stellar-mass-from P3` | matched to A |
| D | `--centre HI` | native H I centred |

A to B translates the same stellar map to the gas origin before grid
deposition. B to C changes the reconstruction at a common origin and
mass, including the outer footprint, mask filling and annular averaging.
C to D changes the stellar normalization alone at the source level.
The stellar mass also sets the NFW halo parameters, so the last step
changes the halo prediction as well. For each force component or signed
contrast, the successive differences telescope to D minus A. The split
depends on the chosen path for a nonlinear response. Compare signed
values before taking absolute differences or computing norms.

The optional scale multiplies both stellar grids after nonnegative
redistribution and before either gravity solve. The target includes
all stellar pixels inside 208 arcsec of the reference centre under
the same photometric calibration. The scale is a sensitivity control.
The nominal M/L and aperture correction in sources.json precede the
extra multiplier stellar_scale. Both input map hashes travel with
the matched case. Native normalization remains the default.

## Periodic reference experiment

The [Grammar baseline](results/ngc1744_centres_1751479/README.md) used
`sbatch provenance/tools/ngc1744_centres.sbatch FULL_REV 1751170 1751472 --ml 0.5 --star-height 0.3 --gas-height 0.2`.
The illustrative scale heights are in kpc. Each of the four cases uses
the fine H I map, harmonic fill, nominal sky, 199.5 arcsec calibration
aperture and a periodic 64 kpc box with 256 cells per side. Both
stellar representations receive separate discrete Newtonian and
QUMOND field solutions. The runner saves midplanes and ring samples
without volume snapshots.

In products/bends_dex.csv each case gives QUMOND minus NFW curvature
in log acceleration. In products/opposite_m_s2.csv each case gives
the corresponding gap in the radial contrast of opposite-side
acceleration differences. The first statistic can be undefined for
nonpositive inward accelerations. Missing intermediate values leave
the endpoint difference available when both endpoints exist.
The sign column tests strict arithmetic sign only. Near-zero gaps
require mesh and boundary checks. Rows share rings and source maps.
Neither table measures observational significance or tests the
compiled AMR solver.

## Projection and beam sensitivity across the four cases

The same job projects cold circular speeds at the fine H I positions
and smooths with the difference between the coarse and fine Gaussian
beam covariances in disc coordinates. This differential smoothing
approximates a change of resolution on an already blurred tracer.
The direct calculation samples the model at the apertures without
smoothing. Neither step reconstructs a spectral cube.

The 16 arcsec ring spacing corresponds to about 0.72 kpc at 9.3 Mpc.
Each triplet uses every second ring. The inner ring at 8 arcsec lies
only about 1.44 mesh cells from the origin. The coarse sky beam has
a major FWHM of 26.54 arcsec. Deprojection, shared flux and shared
rings preclude treating neighbouring samples as independent.

The file beam_cases.csv contains 72 cold predictions with coverage
diagnostics. The file beam_changes.csv compares three QUMOND minus
NFW contrasts before and after smoothing. The acceleration contrasts
use either a known systemic speed or a mean removed separately for
each model and triplet. The linear LOS sum cancels a common speed
offset under radial differencing. For a valid direct circular
projection the known-zero-point acceleration gap must reproduce the
independent force samples. The last column requires one strict sign
over all four cases and both resolutions of the projection for a
given morphology and statistic. Missing support leaves the joint
decision blank. A common sign alone gives no detection significance.

## Separating mesh and periodic boundary sensitivity

After checking the 256³ baseline, [Grammar 1751504](results/ngc1744_centre_grids_1751504/README.md) used
`sbatch provenance/tools/ngc1744_centre_grids.sbatch FULL_REV CENTRE_JOB DISC_JOB`
on Grammar. Use the same revision for both centre jobs. The second
runner verifies both parent archives, copies the original packed maps
and repeats the four cases sequentially. It requests one CPU, 48 GiB
and four hours, with no volume snapshots. The original baseline job
and resource request stay unchanged.

| Run | Cells per side | Box (kpc) | Cell width (kpc) | Difference from baseline |
| --- | ---: | ---: | ---: | --- |
| Base | 256 | 64 | 0.25 | reference |
| Fine | 512 | 64 | 0.125 | finer force sampling |
| Wide | 512 | 128 | 0.25 | increased periodic image spacing |

The original 512 by 512 surface maps remain on a 64 kpc footprint.
The wide calculation pads the source with empty space. Neither change
adds spatial information to the input light or gas maps. The stellar
and gas heights and each case's halo parameters stay fixed.

In each comparison CSV the term column identifies a case or a signed
difference between cases. For example, the mesh shift for translation
is (B fine minus A fine) minus (B base minus A base). A large change
in a signed difference can indicate numerical sensitivity even when
each individual model gap keeps the same sign. The reported minimum
absolute magnitude spans the three grids. Missing measurements leave
the three-grid sign and minimum blank. The comparison measures two
finite changes from the same baseline. It supplies neither a continuum
extrapolation nor a test of the mesh and box interaction. All solves
use the periodic reference operator, without a compiled AMR replay.

## Joint photometric sensitivity

After the H I disc archive passed verification, [Grammar 1751511](results/ngc1744_sky_1751511/README.md) used
`ngc1744_sky.sbatch REV LIGHT_ID DISC_ID --ml 0.5 --star-height 0.3 --gas-height 0.2`
for all four cases at each of six settings on the base grid. The harmonic
and annular mean mask reconstructions each use a uniform sky offset of
minus one, zero or plus one large-scale rms. Positive offsets subtract
more sky. The calibration keeps the corrected P3 catalogue flux fixed
at 199.5 arcsec and changes the measured aperture denominator. The
experiment therefore tests sensitivity conditional on the catalogue
flux. Each change propagates through the mass maps, halo assignment,
field solves and common tracer projection.

For each statistic and aperture, the joint row spans the 24 individual
predictions of the model difference. The joint sign requires all 24
values to be strictly positive or all strictly negative. An incomplete
set leaves the extrema and sign blank. The other rows give separate
results per centre case or paired difference. Sky spans are signed
differences between the +1 and −1 rms predictions. The interaction subtracts the harmonic
span from the mean-fill span. A nonzero interaction quantifies how mask
reconstruction changes the sky response. The settings share the same
image and supply a sensitivity range without a probability measure.
The nominal harmonic run is repeated within the sweep. Mesh and box
checks remain separate. The NFW comparison uses a prescribed halo.

## Measured limits before velocity access

The [sky calculation](results/ngc1744_sky_1751511/README.md) retained
no triplets under either opposite-ray baryon tolerance. The
[grid transfer](results/ngc1744_grid_transfer_1751545/README.md) used
the unrestricted score as a separate diagnostic. The NFW and QUMOND
scores remained separated across the grid tests. The empirical RAR
frequently fell on the QUMOND side. A subsequent
[joint fit](results/ngc1744_joint_score_1751577/README.md) and
[exact overlap check](results/ngc1744_overlap_1751678/README.md)
rule out a common linear separator for the three resolved contrasts
against both controls. Both analyses keep all measured velocities
unopened.

## Common threshold across photometric choices

The sweep records `los_margin.json` separately for resolved and circular
stellar maps. For each complete triplet, cross_min and cross_max span
all 576 QUMOND minus prescribed NFW combinations. Each model can use a
different photometric choice, held fixed across radii. The paired sign
test above can pass even when the cross range includes zero.

For a fixed receding-side convention, let A subtract the line in log
radius through the outer two points from the middle point. Apply A
to the sum of the two opposite sector means of the beam-smoothed LOS
velocities. Retain only triplets complete under every scenario for both
models. For the resulting vectors q and h, solve

    maximise t subject to w · (q_i - h_j) >= t for every i,j
                          2 ||A^T w||_1 <= 1.

The factor two counts both sectors. Combining overlapping triplets
before taking the norm accounts for shared rings. A common systemic
offset cancels. Each smoothed velocity sample can shift by at most
epsilon, so the statistic can shift by at most epsilon. A positive
recomputed gap gives a common midpoint threshold. Errors strictly
below half the gap preserve the classification. The zero-based indices
limiting_q and limiting_nfw refer to the scenarios list. A convex mixture
of pair differences bounds the minimum from above. For any ring vector
y mapping through A to the mixture, the upper bound is max(abs(y))/2.
The code uses dual multipliers and corrects the mapping residual by
least squares. An abstention supplies no classification rule.

The calculation assumes circular motion, fixed orientation, fixed gas
weights, and the sampled photometric settings. The bound describes
additive errors after smoothing. No probability level or empirical
noise estimate follows. A vanishing linear margin allows nonlinear
separation of discrete predictions. A positive margin requires further
checks against streaming, geometry, halo freedom and numerical errors
before any observational test.

### Determining the rotation sign

The linear score above assumes a known receding side. For an unknown
side, use the nested rotation entry. Compute the mean positive-axis
minus negative-axis LOS velocity over all 11 opposite rays and all
three radii of every retained triplet. Count repeated radii once per
appearance. Multiply the score by the sign of the mean difference.
A common velocity offset cancels from both quantities. Reversing
rotation reverses both signs and preserves the oriented score.

If the smallest predicted difference across both models and every
photometric choice is D, per-sample errors bounded by epsilon can
change the difference by at most 2 epsilon. Require D positive and
epsilon strictly below both D/2 and the fixed-direction score limit.
The joint_strict_limit_kms field reports the smaller limit. The same
samples enter both statistics, and the bound requires no independence.
With no common triplets, missing required samples, an ambiguous sign
or no positive score margin, abstain. The in-memory oriented_score
function expects smoothed velocities in the fixed apertures and
returns no score on abstention. No velocity data enter the forecast.

## First moments before and after removing negative pixels

For every resolved source, sources.json records stellar_centroid and
gas_centroid in the common H I frame. The signed arrays include the
selected sky subtraction and mask fill for stars and the original
masked integrated flux for gas. The input weight of a negative pixel
can move a first moment outside the footprint. Treat the signed moment
as an estimator diagnostic only.

For each native ring sum (positive weight − signed weight) times the
two native disc coordinates and divide by the signed total over the
whole component. A zero-net ring can contribute. The sum of these
vectors must recover the change in centroid after the adopted stellar
translation. Uniform mass rescaling cancels. Keep the individual
vectors since opposing contributions can cancel in the global sum.

In stellar_minus_gas the shift vector equals the stellar change minus
the gas change. Project each relative vector by multiplying the minor
component by cos(62 degrees) before taking the sky norm. shift_sky_arcsec
measures the length of the projected change vector. The difference of
the two separation lengths measures only the radial part to first order.
The 11.95 arcsec catalogue centre separation concerns two fixed origins.
Neither the signed nor the redistributed mass centroid defines a new
dynamical centre. No signed mass enters a gravity solve.

## Can opposite directions qualify as equal-acceleration pairs?

The centre, grid and sky runners write ray_matching.csv from the
intrinsic force samples before beam mixing. Keep all nine overlapping
triplets, both stellar representations, and both acceleration frames.
Each row spans four centre cases, twelve centre and grid combinations,
or twenty-four centre and photometry combinations, respectively.
The grid and photometry sweeps do not form a full Cartesian product.

At each of three radii compare eleven paired rays separated by pi.
Take the maximum absolute log10 difference of the two inward Newtonian
baryon accelerations over all 33 pairs. A nonpositive sample invalidates
the entire setting. Report the passing counts and require every setting
to pass for the all-matched flag. The two pilot tolerances of 0.03 and
0.05 dex probe sensitivity. Never select the tolerance, frame, or
stellar representation by the resulting gravity contrast.

Equal sector means can hide large differences of individual rays.
Even equal means do not imply equal means after a nonlinear mapping.
Apply the empirical scalar RAR to each positive radial acceleration
before averaging the opposite-side difference and taking the same
three-ring bend as in odd.csv. For the centred spherical halo the
Newtonian halo contribution cancels. For each valid setting check

    bend(QUMOND − NFW) = bend(QUMOND − empirical) + bend(empirical − baryons).

The second term measures how much of the gap a local scalar relation
alone predicts. The first term can include interpolation-function
differences and projection effects. The empirical extension to local
rays is a diagnostic assumption. A surviving residual does not uniquely
measure nonlocal gravity. The extrema in the table can come from
different settings and cannot be added. A constant frame acceleration
cancels from the linear bend but can change matching and the nonlinear
control. Arithmetic sign agreement carries no significance level.

## Resolve the QUMOND minus empirical term

Use ray_terms.csv to retain signed contributions for the **same**
scenario, frame, stellar map and triplet. Let B denote the linear bend
of the opposite-side difference averaged over the eleven paired rays.
All terms have units of m/s². Apply nonlinear functions on each ray.

The empirical curve in ngc2403_cpu512_radial_holdout.py uses
E(g) = g / [1 − exp(−sqrt(g/a0))]. The phantom source in
analyze_qumond_spherical_reference.py uses the simple function
nu(y) = 1/2 + sqrt(1/4 + 1/y), with y the Newtonian field magnitude
divided by a0. Both scales equal 1.2e−10 m/s². For an inward radial
sample g define S(g) = g nu(g/a0). With in-plane tangential component t,
define V = g nu(hypot(g,t)/a0), extended to zero at zero magnitude.
Reflection symmetry removes the vertical component in the midplane.

For the origin-subtracted frame, V uses the Newtonian vector after
subtracting the vector at the origin. The stored local field L applies
the vector law first and then subtracts the transformed origin vector.
In the raw frame L equals V. Q denotes the solved field in the chosen frame.

| Column stem | Signed contribution |
| --- | --- |
| simple_minus_empirical | B(S − E), change of interpolation function |
| vector_minus_simple | B(V − S), tangential contribution to the magnitude |
| origin_order | B(L − V), order of subtraction and nonlinear mapping |
| qumond_minus_local | B(Q − L), solved field versus local vector prescription |

The sum equals B(Q − E) when all 66 inward samples are positive.
Otherwise the scalar terms remain blank. B(Q − L) and B(L − V) can
still be evaluated. Subtraction of constant Cartesian accelerations
leaves B(Q − L) invariant. The remaining terms can change separately.
The decomposition depends on the sequence of controls. B(Q − L)
also includes grid, sampling and periodic boundary effects. Check the
mesh and box variations before interpreting a residual as a property
of the field equation. The centred NFW control cannot establish the
range of responses of cosmological haloes.

## Velocity forecasts conditional on opposite-ray matching

The sky sweep keeps the unrestricted forecast in `los_margin.json`.
Before reading projected predictions, use only scenario labels, aperture
geometry and the Newtonian baryon mismatch from `ray_terms.csv`. Require
one entry per triplet, frame, stellar representation and setting
(9 × 2 × 2 × 24). A blank mismatch excludes the triplet for the affected
stellar representation. Missing rows, duplicate keys and nonfinite
numeric entries invalidate the input table.

Report both fixed tolerances (0.03 and 0.05 dex) in
`los_equal_gbar.json`. For each stellar representation separately, require
every pair within each triplet to pass in both frames across all 24
settings. The comparison matches opposite sides within each setting.
Baryon accelerations may still differ between settings and across radii.
Record exclusions for invalid baryon accelerations, excessive mismatch
among otherwise valid triplets and incomplete projected velocities among
matched triplets. Check all three radii against the beam table.

Recompute the velocity contrast weights and rotation sign limit on the
surviving triplets, retaining all 24 × 24 model combinations. Empty
support gives no weights and no gravity inference. The frame requirement
applies to intrinsic matching only. Beam mixing can bring unmatched
emission into a selected aperture. A positive margin quantifies separation
from the specified NFW prescription under the adopted velocity assumptions.
A flexible halo, noncircular motions and independent cube recovery remain
separate tests.

## Can the empirical RAR produce the projected signal?

Apply the empirical scalar RAR to the raw inward Newtonian acceleration
at each H I emission position before converting acceleration to circular
speed. Project the speed with the same inclination and azimuth as the
cold QUMOND and NFW curves. Apply the same fine H I weights and additional
Gaussian smoothing to the coarse resolution. Repeat at the nominal rays
without smoothing for the direct control. Keep the zero velocity convention
at the exact origin. Elsewhere any positive flux from an undefined scalar
prediction invalidates the affected beam. No redistribution of flux over
valid pixels is allowed.

The centre runs store both velocity bends and the largest unusable flux
fraction in beam_cases.csv. The sky sweep writes los_empirical.json for
the full and both matched selections. Freeze the QUMOND versus NFW
triplets, weights and threshold before evaluating the empirical scores.
For each setting, report the signed change from direct to smoothed score.
In the common disc orientation the smoothed score difference satisfies

    Q − NFW = (Q − empirical) + (empirical − NFW).

Only the classification step uses the inferred rotation sign for the
empirical map. A zero sign leaves the classification ambiguous. Missing
values do not change the selected triplets. Above and below counts describe
correlated calibration scenarios, with no interpretation as probabilities.

A synthetic disc with equal radial accelerations on opposite rays and a
single bright tracer gives zero direct bend and a nonzero smoothed bend.
The beam redistributes contributions from different radii and projection
angles. A score above the threshold for the scalar law therefore weakens
an interpretation specific to QUMOND. A score below the threshold alone
cannot establish a detection of the nonlocal field contribution.

## H I weighting at fixed gravity

The nominal tracer clips negative H I samples and rescales the remaining
flux within each 16 arcsec ring to retain the signed ring total. The
alternative clips without rescaling. A constant multiplier cancels from
a normalized beam centroid, but changes between rings can affect a beam
that spans multiple rings. The alternative also allows flux from a ring
with zero signed total and some positive pixels. Keep both gravity planes
and the beam kernel fixed. Only the tracer weights change. The alternative
does not provide a mass estimate.

The clipped columns in beam_cases.csv record the resulting velocity bends
and differences between sides. For each conditional forecast,
los_tracer.json applies the original weights, triplets and threshold to
both models for every photometric setting. Keep a positive clearance
above the threshold for QUMOND and below for NFW. Require positive mean
side differences for both models. Report no joint error limit if any
setting loses the threshold or rotation sign or lacks coverage.

For the surviving cases, take the minimum of the nominal joint bound,
every alternative clearance and half every alternative side difference.
The unit bound on the absolute sum of the score coefficients limits the
score shift to one per-sample error. Opposite sides can move in opposite
directions, doubling the error in the sign statistic. Require errors
strictly below the reported limit. The bound covers only the two tracer
choices and leaves uncertainty in the gravitational gas source separate.

### Transport to an independent simulated disc

Use --frozen-scores with the sky run's los_equal_gbar.json and --cutout
in ngc1744_zoom_transfer.py. Record the score file digest. Do not fit
weights, discard individual rays or reuse the observed-galaxy decision
threshold on the zoom. Each photometric representation supplies a
different set of weights on the same simulated disc. Require the
original tolerance at every selected opposite ray in the centre-subtracted
baryonic field. The zoom check covers only that frame. It does not
repeat the raw-frame selection or guarantee photometric similarity.

For each direct and beam comparison, compute four signed scores in km/s
using the fixed triplet weights. Compare the actual gas and native
circular velocities to QUMOND and total Newtonian predictions from the
same periodic cutout. The margin is distance to the reconstructed
halo score minus distance to the QUMOND score. A positive value favours
QUMOND in absolute distance. Opposite signs for gas and native circular
motion flag a reversal. The halo is the simulated dark matter distribution.
The native circular minus cutout halo term retains reconstruction effects.
The radial, vertical and excess azimuthal terms must sum to the gas minus
native circular score. Unresolved sampling and a nonpositive rotation
sign prevent the decomposition.

For a fixed selection, allow every sampled velocity in all four fields
to change by at most epsilon. Each score and the model midpoint move by
at most epsilon. Preserve the model ordering, both sides of the midpoint
and the rotation signs by requiring epsilon strictly below the minimum
of half the model separation, half each distance to the midpoint and
half each mean sector difference. A zero limit gives no guarantee.
The bound excludes changes in the tracer weights and baryonic selection.
The zoom projection samples the disc midplane with imposed H I weights.
No observed velocity or fitted halo enters the diagnostic.

### Scalar RAR under both tracer choices

The sky runner also writes los_empirical_tracer.json. Keep the selected
triplets, velocity weights and decision threshold fixed for each
representation and tolerance. Evaluate the scalar RAR at the emitting
positions with the same gravity map for both tracer choices. Verify
the direct scalar contrast is unchanged. Recompute the beam centroid
with the clipped tracer and store the alternative scalar prediction,
rotation statistic, unusable flux and paired changes in oriented score.
A change from strictly above to strictly below, or conversely, gives
opposite classifications. A missing or tied score cannot show a switch.

Require the nominal NFW and QUMOND tracer check to pass. Only report
separation from the scalar control when both tracer choices on every
map also give a positive scalar rotation statistic and a scalar score
strictly below the original threshold. Reduce the tracer error limit
by taking the minimum with every scalar clearance and half every
scalar side difference. The extra test covers a scalar law and the
nominal NFW prescription at fixed gravity and cold circular motion.
The separate halo, streaming and resolution checks still apply.
No observed velocities enter the forecast. Existing tables lacking
the clipped scalar columns require new forecasts before use.

### Cross both H I tracer choices with the halo grid

Read los_halo_tracers.json alongside los_halos.json. Keep the original
decision rule for the full sample and the 0.03 and 0.05 dex selections.
For each photometric scenario and representation, recompute the beam
centroid for every NFW and DC14 prediction with clipped positive H I
weights. Keep the stellar and gas gravity planes unchanged. Pair the
results by scenario, profile, stellar offset and concentration offset.
Check the nominal NFW score shift, clipped clearance and rotation sign
statistic against the independent beam contrast calculation when both
orientations are positive.

Report a strict crossing only for positive orientations and opposite
nonzero clearance signs. A tie, missing ray, failed rotation check or
uncalibrated halo prevents a guarantee. For each family take the least
of its two tracer limits and the two-tracer nominal QUMOND and NFW
limit. This last requirement retains the nominal reference even for
the DC14 comparison. A surviving limit applies to per-sample velocity
errors strictly below it across this discrete grid. It gives no bound
between grid points or under changes to the gravitational gas source.
The calculation uses model velocities only.

### Continuous mixing of the two H I tracer maps

The sky runner writes los_tracer_mixtures.json before any velocity
access. For a fixed gravitational field, let a and b be two predicted
centroids of one beam with positive fluxes A and B. Mixing the tracer
maps in proportions 1-t and t gives a centroid

    ((1-t) A a + t B b) / ((1-t) A + t B).

Each centroid lies between a and b. The fraction of the second
centroid depends on the beam. The score over many beams can therefore
leave the interval spanned by the two endpoint scores.

For a sufficient test, allow every selected centroid to vary independently
within its interval. Minimize the mean side difference using the lower
endpoint on the first side and the upper endpoint on the second, counting
repeated rings as in the frozen rotation rule. Require a positive result.
Combine triplet weights at shared radii before minimizing the QUMOND
score or maximizing each halo score. Preserve the nominal NFW control
for the DC14 check. The strict per-sample limit is the minimum of half
the worst side difference, every positive threshold clearance and the
existing two-map limit. A missing prediction prevents a guarantee.

Abstention need not imply any single mixture reverses the decision.
The interval test covers cold QUMOND and the sampled halo families
with a common beam and fixed source masses. The empirical RAR uses the
same interval test on the projected velocities of individual emitters
after beam averaging. No change to the H I gravity source, smoothing
kernel or galaxy sample is included.

For each selection and stellar representation, compare the empirical
endpoint scores reconstructed from the individual beam centroids with
the scores from the triplet tables. Keep the threshold fixed. The
empirical rows of los_tracer_mixtures.json retain the smaller of half
the minimum side difference and the minimum signed clearance below
the threshold for each scenario. A null entry means the rotation sign
or coverage could not be guaranteed. A nonpositive clearance in the
independent intervals does not identify a realizable mixture.

Require a pass of the original two-map scalar test, then require
positive limits for QUMOND, the nominal NFW halo and the scalar law
over all scenarios. For each passing halo family report the tighter
of the family and empirical limits as including_empirical_strict_limit_kms.
If the scalar test abstains, retain the separate halo assessment and
omit the combined bound. A halo-only pass cannot establish a distinct
prediction of the QUMOND field equation.

### Angular mass changes during H I registration

The disc job writes measured/angular_mass.json for each of the two
map resolutions in one file. For each 16 arcsec ring and m = 1, 2, 3,
sum the pixel masses times (cos m phi, sin m phi) before and after
nonnegative redistribution. Measure phi from the positive major axis
towards the positive deprojected minor axis. Assign a central pixel
zero angular weight. Keep both components in solar masses of H I.
The two odd modes reverse sign under a half turn. The second mode
provides an even comparison. A mass harmonic alone cannot predict a
velocity contrast.

Let N be the magnitude of the negative mass removed in one ring.
Rescaling the positive pixels removes another N from the positive
part, so the absolute pixel changes sum to 2N. The triangle inequality
bounds the change of every angular moment by 2N. Retain empty and
zero-net rings. Sum the lengths of the changes over rings before
dividing by total signed disc mass to prevent radial cancellation.
The ratio can exceed one. The audit measures the effect of changing
the representation of the same intensity map. It does not estimate
the noise or assign a physical interpretation to negative intensities.

## Registration of the stellar mosaic in the gas frame

The P1 mosaic and P2 mask headers specify RA---TAN and DEC--TAN.
Both also contain third-order forward SIP coefficients. The
[S4G pipeline description](https://irsa.ipac.caltech.edu/data/SPITZER/S4G/docs/pipelines_readme.html)
identifies the P1 product as a mosaic at 0.75 arcsec per pixel.
[Astropy's SIP note](https://docs.astropy.org/en/stable/wcs/note_sip.html)
explains why the presence of coefficients alone cannot establish
whether a mosaic requires a distortion correction.

The photometry runner retains the original linear placement. For each
centre the light-map routine passes the original zero-based x and y
indices of every source pixel to the registration check in memory.
Include masked pixels because the reconstructed light fills the holes.
Transform the indices through the celestial TAN projection and measure
sky offsets about the adopted H I centre before disc deprojection.
In geometry.json, disc_registration_arcsec gives two comparisons.

* linear_minus_tan uses the local linear offsets plus the stored
  stellar translation exactly once, minus the direct TAN positions.
* sip_minus_tan applies the forward distortion to a copy of the WCS
  and subtracts the direct TAN positions for identical pixels.

Each entry reports the unweighted RMS and maximum displacement in
disc arcseconds, the zero-based pixel at maximum displacement and
the signed major and minor components there. The SIP calculation
tests sensitivity only. Neither comparison estimates an absolute
astrometric error or selects a dynamical centre. The archived job
1748749 predates the check. Synthetic tests exercise the sign of the
translation, a rotated image with reversed parity, a crossing of zero
right ascension and a known quadratic distortion.

### Evidence for the NGC 1744 mosaic convention

The [header record](results/ngc1744_public_inputs/drizzle.json)
identifies 70 distinct input names in the P1 image. D001 through D070
all record WDRIZZLE 3.4.2, header WCS geometry, the same channel 1
coefficient file and the same output mosaic. The P2 mask repeats the
same history. The two headers describe one set of exposures. PIXF
records the drizzle drop size and must not be used as a plate scale.

The [registered FITS convention](https://fits.gsfc.nasa.gov/registry/sip.html)
identifies SIP axes by the -SIP suffix. Neither mosaic axis carries the
suffix. The drizzle history supplies additional evidence of geometric
processing upstream. Retain the TAN solution for the direct sky check
and do not apply the detector polynomial again to the nominal stellar
mass map. The coefficient filename does not establish the contents of
the file, the final astrometric residual or alignment with the H I map.
Keep the alternate displacement diagnostic separate from the uncertainty
budget until an independent reference constrains the registration.

From the repository root, reproduce the record using the two stellar
FITS files in [the photometry manifest](results/ngc1744_public_inputs/photometry.sha256).

    python provenance/tools/ngc1744_mosaic.py /home/kjhan/BackUP/rar/data/mhongoose/ngc1744

The standalone check reads only primary headers. The photometry runner
also checks the input hashes and compares the mask and image WCS before
measuring the light. The archived photometry run predates the new check.

### Predicting light in withheld sectors

The photometry runner writes P3_withheld.csv and HI_withheld.csv
alongside the two unmodified stellar maps. For each centre and each
4 arcsec shell, split the observed disc pixels into eight 45 degree
sectors starting at the positive major axis and increasing towards
the positive minor axis. Withhold one sector across the full shell
width and fit the other observed pixels. Both the constant and harmonic
fits exclude the original mask and the withheld pixels. The harmonic
fit includes a radial slope and angular modes one and two.

For paired rows the signed bias is predicted minus measured total
flux in mJy on the withheld pixels. The mean absolute error in mJy
per pixel detects cancellations in the signed sum. Combine pixel
errors using test_pixels as weights. Report empty sectors and
rank-deficient training sets separately. Neither supplies a zero error.
The condition number describes the training design only.

Every observed pixel enters one test sector per centre. Training
sets overlap, the two centres reuse the same image, and adjacent
sectors can share light through the point spread function. The
comparison tests extrapolation into angular gaps on visible parts
of the disc. It cannot measure the unobserved flux behind actual
masks or establish the dynamical centre. Retain both restoration
methods for the gravity calculation. Job 1748749 predates the test.

### Angular structure of the stellar mask reconstruction

The P3 and HI shell tables report the real and imaginary components
of sum[(F - mean(F)) exp(i m phi)] in mJy for m = 1, 2 and 3.
Use the same discrete pixels for the restored ring and its circular
counterpart. Set the phase factor to zero at the exact centre. Odd
modes change sign under a half turn. The second mode retains its sign.
The visible and filled terms add to the total vector. Both terms use
the restored mean, so the visible term also depends on the fill rule.
Mean filling gives zero direct filled contrast by construction.

The withheld tables measure the change in each moment on the observed
support alone. Replace only the test wedge and recompute the mean over
all observed pixels in the shell. Equivalently, multiply each prediction
error by the phase factor minus its average over the observed support
and sum over the wedge. The signed vector retains orientation and
accounts for irregular sampling. A zero integrated flux error can still
change a moment. Empty and rank-deficient cases have blank errors.

The two sets of moments have different pixel support. Neither measures
an error in the unseen light or a change in acceleration. Both precede
the nonnegative redistribution and the projection onto the gravity mesh.
No kinematic data enter the calculation.
