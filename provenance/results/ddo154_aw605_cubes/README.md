# DDO 154 paired AW605 channel data

Retrieved 2026-12-15 from the [NRAO LITTLE THINGS archive](https://bulk.cv.nrao.edu/littlethings/ddo154/HI/).
The unmodified [natural](https://bulk.cv.nrao.edu/littlethings/ddo154/HI/DDO154_NA_ICL001.FITS)
and [robust](https://bulk.cv.nrao.edu/littlethings/ddo154/HI/DDO154_R_ICL001.FITS)
images reside in /home/kjhan/BackUP/rar/data/littlethings/ddo154/.
The local SHA-256 manifest includes both moment-zero maps for comparison.
The cube files total 918601920 bytes and stay outside Git.

The [header audit](headers.json) used the --headers-only option of
[ddo154_cube_noise.py](../../tools/ddo154_cube_noise.py). Both FITS files
passed Astropy verification and the last extension ends at the file
boundary. The two 1024 by 1024 sky grids coincide with the existing
moment maps. The restoring beams agree separately with the associated
maps. Both cubes have 108 planes in Jy/beam and identical velocity
coordinates. Preserve the original FELO-HEL and VELREF 2 metadata.
Astropy translated the legacy spectral coordinate to VOPT-F2W and
reported BARYCENT. Use the same conversion for both cubes. No additional
frame conversion was applied. The archive gives no independent AH656
measurement here.

## Paired noise check

The optional Grammar job ddo154_cube_noise.sbatch REV reads both
weightings from a shared central 512 by 512 pixel area. Keep the
high and low sides separate at absolute offsets of 90 to 115 km/s
from the reference channel at 375 km/s. The intervals are candidate
line-free channels. Check means and RMS per channel for contamination
before adopting a noise model. No brightness cut enters the selection.

Subtract one spatial mean per channel and weighting. Retain zero-lag
cross correlations separately by channel. At positive offsets report
normalized inner products over overlapping samples only, with the
earlier or lower index on matrix rows and shifted index on columns.
Both matrix axes follow natural then robust order. Test lags 1 to 4
in channel index and 1, 2, 4 and 6 pixels along each image axis.
Channel index increases toward lower velocity. No periodic wrapping.

The check can identify shared noise and differences between spectral
sides. No mask reconstruction, rotation fit or inference on gravity
is included. Even apparently clean channels cannot on their own
establish the covariance of masked velocities in emission channels.
See the [map inventory](../ddo154_littlethings_inputs_20261202/README.md)
for common visibilities and limitations of the released masks.

## Channel integration of the nominal gravity predictions

The optional `ddo154_sky.sbatch REV --channels` branch includes the
response audit. Allow 60 minutes on one CPU with 4 GiB. Use only stored
spectral coordinates from the cubes here. The separate noise job
reads actual channel images. The header check verifies equality of
both the 108 channel centres and the 109 half-pixel edges.

For the two heights and two restoring beams use the fixed reference
geometry (67.9 degrees inclination and 226.1 degrees PA), 1.5 arcsec
sky sampling and 64 kpc box at 1024 cells per side. Use the published
drift term for all three gravity profiles and the same fitted sign
and systemic velocity from the seven observed harmonics per map.
Hold the Iorio dispersion profile fixed. Integrate a local Gaussian
between adjacent optical velocity edges before combining the vertical
layer, beam and sky sampling. Channel values represent integrated
flux. Use channel centres for recovered moments. No full cube is
written. Check flux closure against the projected mass and recover
the analytic continuous centroids through a separate direct projection.

For each height and beam generate a reference spectrum from Iorio
streaming and dispersion. Divide integrated flux by channel width
before selecting channels at zero, 5 and 20 percent of the local
reference peak. Use the same selection for QUMOND and both nominal
NFW anchors. Retain even disconnected selected channels. Fail on
an empty masked spectrum. Compare the two apparent QUMOND minus NFW
bend differences with the continuous limit and retain sign changes,
flux fractions and centroid and width shifts. No individual pixel
or channel is treated as independent evidence.

The rectangular optical velocity bins approximate spectral response.
The peak cuts probe sensitivity to line wings. Neither cut reproduces
the published manual mask. Calibration still requires noisy cube
recovery with a defined common reduction. Both model families use
the same published pressure correction in this test.

## Angular sampling of the published moment maps

Use ddo154_sky.sbatch REV --angular. No channel cubes are required.
Keep PA 226.1 deg and inclination 67.9 deg. Use the shared natural
and robust brightness footprint before reading velocities. Project 64
equally spaced directions per ring from 120 through 300 arcsec in
30 arcsec steps. Accept the nearest common pixel within the square
root of the pixel area in the same annulus. Reject duplicate pixels.
Record holes by zero-based ring and angle index.

Split into eight interleaved sets of eight directions. Phase j starts
at 360 j / 64 degrees from the positive major axis. Retain a phase
only with all 56 samples. The dense reference pools all retained
phases. Fewer than two phases preclude an angular comparison. Refit
a global offset and seven cosine amplitudes at actual pixel positions
for each selection. Hold rotation sense fixed from the common footprint.
The same extraction acts on the projected model response matrix.

For each bend separately, positive abs_halo_minus_abs_qumond_dex means
a smaller absolute QUMOND residual. Compare only matching mesh, box,
pressure and gas height. Evaluate two sky steps, two gas heights and
both map weightings. A flip relative to the pooled estimate measures
sampling sensitivity. Shared data, correlated beams and overlapping
rings preclude independent votes or significance from flip counts.
The tests use synthetic velocities. No observed outcome is assumed.

## Shared ring bias under correlated reductions

The angular job reports common_ring_bias for each nominal halo anchor,
pressure prescription and gas height. Compare all common pixels alone
and then add the union of complete phases and every complete phase.
Require one fractional correction per apparent rotation ring across
both map weightings, sky steps, force grids and included sky selections.
The question concerns simultaneous weak preference on both bends.
No independence assumption or vote count enters the comparison.

Let q and h denote observed minus predicted bends for QUMOND and NFW.
A shared speed change adds t = W x to both residuals, with x equal
to twice the base-ten log of the corrected to original speed ratio.
QUMOND is at least as close when (h-q)(t+(h+q)/2) is nonnegative.
Reverse the inequality for NFW. Treat model gaps up to 1e-13 dex as
unresolved. Intersect bounds separately for each bend. Empty intervals
exclude a common correction even with arbitrarily large log shifts.

For a symmetric fractional speed bound f, each log interval has
half-width 2 atanh(f) / ln(10). The common midpoint cancels under W.
Minimize the largest absolute centred log shift with both bend intervals
enforced. Check the linear program against a dual bound and reconstruct
the actual seven fractional changes in increasing radius order.
The minimum fraction measures sensitivity to an imposed common radial
bias after extraction. No calibrated velocity errors enter the test.
Individual map biases and physical model errors can differ. A conflict
does not exclude a gravity law. Only synthetic examples have been tested.

## Paired ring noise from AW605 channel maps

The optional Grammar invocation with --mem=4G and
ddo154_cube_noise.sbatch REV --rings adds a fixed-window rotation
estimate to the original sideband diagnostics. Use one CPU for up to
five minutes. The job reads the two cubes and both moment-zero maps.
Only the JSON table, source, manifests and logs remain in the job
directory. The input checksums must match before and after extraction.

[Ring extraction](../../tools/ddo154_ring_noise.py) retains pixels
nonzero in both moment-zero maps, with PA 226.1 degrees and inclination
67.9 degrees. Use seven disjoint 30 arcsec annuli centred from 120 to
300 arcsec. The design X fits one systemic offset and seven amplitudes
of sin(i) cos(theta). Sum channels within 65 or 80 km/s of 375 km/s
using positive velocity widths from the FITS channel edges. With
integrated intensity F and first moment numerator M at each pixel,
solve X' diag(F) X b = X' M. Retain signed flux without per-pixel
division or clipping. Reject ill-conditioned or indefinite normal
matrices and inconsistent rotation senses. The reported speeds are
absolute amplitudes. The windows test sensitivity to line truncation
and added noise. Neither window reproduces the original tilted-ring fit.

For additive channel noise E, the first-order perturbation of b is
the inverse normal matrix times X' [dM - diag(dF) X b]. Both terms
use the same noise planes. Retain the systemic offset in the solve,
then keep the seven speed responses including the fitted sign.
Use the paired raw sideband images as zero-mean noise realizations
without subtracting a fitted spatial baseline. Check the separate
channel means and RMS for contamination before interpretation.

In each sideband of n channels, the empirical spectral lag d uses
all n-|d| overlapping pairs and denominator n. Multiply the lag by
max(0,1-|d|/B) for B = 1, 3, 5 channels. Assume stationarity in
channel index across the target window. Summing outer products over
zero-padded shifts of length-B blocks gives the same positive
semidefinite covariance without wrapping the spectrum. The
[tests](../../tools/test_ddo154_ring_noise.py) compare the Gram
matrix to the explicit lag sum and the linearization to finite
differences. The two weightings share every spectral shift.

Each matrix orders seven natural speeds then seven robust speeds
in increasing radius, in squared km/s. Inspect adjacent for the six
neighbour correlations per weighting and same_ring_cross for the
correlation across weightings. Do not invert the joint matrix as
an independent 14-ring likelihood. Few channels, emission leakage,
selection on the moment maps and correlated imaging artifacts limit
the estimate. The covariance is conditional on the measured flux,
footprint and geometry. It excludes pressure correction, inclination,
noncircular motions and mask uncertainty. It cannot replace the
published circular-speed covariance in the Paper I comparison.

### Direction of the weighting shift

The optional --directions mode includes --rings and compares robust
minus natural weighting against QUMOND minus nominal NFW. Use 4 GiB
for either ring mode. The runner pins the published table and the
[seven-ring comparison](../ddo154_force_grid_1749741/). It checks
both archived model distances before projecting the new measurements.

For each window let d = 2 log10(Vrobust/Vnatural) and
m = 2 log10(Vqumond/Vnfw). Apply either six adjacent differences
or the two fixed bend contrasts, then whiten with the corresponding
projection of the original circular-speed covariance. Both choices
remove a constant offset. In those coordinates signed_fraction is
the dot product of d and m divided by the squared length of m.
A value of +1 means a shift of one model separation toward QUMOND
along that axis. Inspect model_distance and perpendicular_distance
as well. A small model gap can amplify a small change in the data.

The two weighting estimates share channel noise. paired_sd propagates
their joint matrix through the derivative of signed_fraction.
independent_sd drops only the cross blocks as a diagnostic.
The metric, grid, height, halo, velocity window and noise variants
reuse the same galaxy. The model directions use circular speeds
without beam convolution. The measured shifts use apparent rotation
without pressure correction. This measures sensitivity to imaging
choices and cannot establish a preferred gravity model.

### Can weighting reverse the ordering?

For each weighting, raw_margin reports the squared distance to
nominal NFW minus the squared distance to QUMOND. Positive values
favour QUMOND under the selected metric. The robust minus natural
change must equal twice the squared model distance times
signed_fraction. The runner verifies this identity on every raw pair.

For fixed_pressure_margin add the square of the tabulated Iorio
pressure speed to each extracted rotation speed squared at the same
radius before taking logarithms. The seven entries are rows 8, 10,
12, 14, 16, 18 and 20 of the 26-row table, counted from one. Keep
the metric and pressure profile identical across both weightings.
The resulting speeds can differ from published circular speeds
because the rotation estimator differs and the table is rounded.

Within each case opposite_order requires strictly opposite signs.
A tie, or a difference with a large noise estimate, provides no
evidence for a robust preference. The two marginal standard deviations
and the paired standard deviation of the change use derivatives at
the measured speeds with the pressure term held fixed. The latter
uses the full 14 by 14 covariance. The transferred pressure profile
is a sensitivity test. It omits pressure uncertainty, changes in gas
dispersion with weighting, and differences in beam response. Neither
margin is a likelihood ratio or a test against fitted halo families.

### Common restoring beam

The optional --matched mode includes --directions and repeats the
comparison at the natural restoring beam. Request 4 GiB. Keep the
native pair in rings and directions. The matched object contains
the Gaussian kernel metadata, the common pair (natural and smoothed
robust), the corresponding directions, and the smoothing pair
(native and smoothed robust). The latter pair isolates the change
within one cube. Each pair retains the cross covariance in its own
14-speed matrix. These are overlapping measurements.

The [beam matcher](../../tools/ddo154_beam_match.py) subtracts the
robust Gaussian covariance from the natural covariance in east and
north coordinates. It uses both position angles, maps the difference
through the inverse celestial pixel matrix and verifies the sampled
kernel moments. The tangent-plane pixel matrix is held constant.
Scale Jy per beam by the target to source beam area ratio after
unit-sum smoothing. Filter signal and sideband channels separately
before applying the unchanged common mask. No smoothed cube is saved.

Compare the signs and magnitudes of native and common margins for
the same window, pressure choice, metric and model pair. If their
orderings differ, the comparison is sensitive to angular resolution.
A residual difference can include sampling of spatial frequencies,
deconvolution residuals, masking and correlated noise. Equal Gaussian
restoring beams do not ensure identical interferometric response.
Neither stellar nor gas mass models are recomputed in this test.
