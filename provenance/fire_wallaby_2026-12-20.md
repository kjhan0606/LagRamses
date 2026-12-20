# External halo comparison with FIRE-2 Core

We use the [FIRE-2 public release](https://flathub.flatironinstitute.org/fire)
and the [Core release notes](https://users.flatironinstitute.org/~mgrudic/fire2_public_release/core/README.txt).
[Wetzel et al. (2023), Table 1](https://arxiv.org/pdf/2202.06969)
gives the approximate halo radii at 200 times the mean matter density,
host masses, stellar masses, dark matter mass resolution and softening.
The Core physics lacks AGN feedback. These external hydrodynamic zooms
cannot replace our paired calculations with AGN feedback. They offer
examples of profiles that have formed in ΛCDM. The selected hosts do
not sample a volume-limited population.

## Snapshot and units

[1795236](results/rar_fire_probe_1795236/) identified the five m11
Core hosts with a single snapshot file at z = 0 and the corresponding
tracking files. This file selection omits m11q. It does not use any
target velocities. Each job reads byte ranges of snapshot 600, checks
the server entity tag and file size and records the offsets and SHA-256
hashes. No particle snapshots are added to this repository.

For the primary host we used host.position[600,0] in comoving kpc.
We divided the particle coordinates and box length by h, applied the
minimum image convention and multiplied by the scale factor. Snapshot
masses in units of 10¹⁰ M☉/h give masses in M☉ after conversion. We
counted gas, high-resolution dark matter, low-resolution dark matter
and stars separately (types 0, 1, 2 and 4). Checks include the stellar
centroid in 2 kpc, particle masses, the total mass at the published
rounded radius and 90% of the stellar mass inside 20 kpc.

Jobs 1795243 and 1795246 stopped while parsing the quoted HTTP tag
and scalar snapshot index. Job 1795250 reconstructed m11i but failed
the 50 kpc contamination check. The first coarse particle is at
27.261 kpc. We preserved this failure and marked the shorter profile
as partial. We exclude every bin containing a coarse particle and all
larger radii. Our transfer is restricted to R ≤ 20 kpc and requires
every ring to lie inside the clean profile. A lack of low-resolution
particles inside the sphere does not remove tidal forces from outside.

## Conditional transfer

We take flag-0 DR1 candidates with the previous joint distance draws
and both photometric stellar mass proxies between 10⁸ and 10^9.5 M☉
at the median distance. We chose this range after inspecting the mass
catalogue. The only central candidate is J124433−021916. J123636+063715
and J124531−003203 are candidate satellites. For the satellites this is
a diagnostic with unstripped host profiles. It does not model infall.
The stellar masses are photometric aperture estimates and need not
equal the FIRE definition.

For each draw we convert all three angular radii at the same distance.
We add G M_DM(<R)/R² to the Newtonian acceleration of the WALLABY
baryons. The donor contributes no gas or stars. No length or mass
normalization of a simulated halo is fitted to a rotation curve.
We interpolate the cumulative mass in 10 pc bins and bound the speed
variation from the two enclosing bin edges. The spherical monopole
omits asphericity and exterior tides. The native table separately
lists the spherical acceleration of the simulated baryons and of
all simulated matter. It does not use the WALLABY baryons.

We use the [existing 4096 distance and NFW draws](results/rar_p2_wallaby_nfw_1769197/)
with the [updated gas profiles](results/rar_p2_map_transfer_1795190/)
in both models. For an optional mass check we keep only draws with
|log₁₀(M★,90 / M★,phot)| ≤ 0.3. This is a sensitivity window and
does not assign probabilities to the simulated haloes. The NFW
calculation already conditions on stellar mass and has no such cut.

For each coherent draw, raw1 is the largest absolute value of
V_model/V_Q − 1 across the three rings. The shape diagnostic
reports (max x − min x)/(max x + min x) for x = V_model/V_Q.
It removes a single multiplicative speed factor. Raw2 and shape2
omit the half-beam radius. The suffixes 16, 50 and 84 are percentiles
over the same distance draws for each donor. They do not describe
uncertainty in the population of haloes, the instrumental response
or observed velocities. The 5% count is descriptive.

## Verification at the primary site

[The first transfer](results/rar_fire_transfer_1795267/rings.csv) used m11i
and J124433−021916. Under the constant star formation rate prior, the
median difference between the logarithms of the donor and photometric
stellar masses is +0.057 dex. Under the formed mass prior it is +0.457 dex.
The respective counts within the optional mass window are 3868 and 428
of 4096. These are distance samples of a single galaxy. They are not
independent realizations of structure formation.

| Radius (beams) | Median R (kpc) | V_Q (km/s) | V_m11i (km/s) | Paired V_Q − V_m11i (km/s) |
| --- | ---: | ---: | ---: | ---: |
| 0.5 | 2.07 | 27.93 | 30.84 | −2.91 [−4.11, −1.55] |
| 1.5 | 6.21 | 66.29 | 60.30 | +6.00 [+4.90, +7.21] |
| 2.5 | 10.35 | 90.54 | 72.23 | +18.31 [+14.61, +22.35] |

These figures use the constant star formation rate prior and the full
distance distribution. Brackets give the 16th and 84th percentiles.
For this donor, 1,892,043 high-resolution dark matter particles lie
within the tabulated halo radius. The innermost aperture contains
as few as 1235 across the draws. The smallest inner radius exceeds
24 dark matter softening lengths. The largest speed range from mass
binning is 0.251 km/s or less. These checks cannot establish force
convergence in the galaxy. We have no repeat at higher mass resolution.
The convolved line profiles and pressure support are outside this test.

## Combined comparison

| Job | Host | Approximate R200m (kpc) | High-resolution DM particles within R200m | M★,90 (10⁹ M☉) | Last exported radius (kpc) |
| --- | --- | ---: | ---: | ---: | ---: |
| [1795254](results/rar_fire_profile_1795254/) | m11i | 133 | 1,892,043 | 0.919 | 27.26 |
| [1795255](results/rar_fire_profile_1795255/) | m11e | 171 | 4,072,233 | 1.373 | 50 |
| [1795256](results/rar_fire_profile_1795256/) | m11h | 184 | 4,962,803 | 3.589 | 50 |
| [1795257](results/rar_fire_profile_1795257/) | m11d | 213 | 7,654,298 | 3.851 | 50 |
| [1795258](results/rar_fire_profile_1795258/) | m11b | 114 | 4,272,461 | 0.0445 | 50 |

The profiles use 10,424 M☉ per high-resolution dark particle for m11b
and 38,899 M☉ for the other four hosts. The counts do not imply a
million stellar particles within the luminous discs. m11b has only
34,614 star particles inside the tabulated halo radius. Its low mass
makes it a useful control for the dependence on the donor.

[Figure (PDF)](results/rar_fire_figure_1795292/j124433.pdf) · [Velocity differences](results/rar_fire_suite_1795288/rings.csv) · [Joint statistics](results/rar_fire_suite_1795288/joint.csv) · [Native spherical RAR](results/rar_fire_suite_1795288/native.csv)

![J124433 predictions for the two stellar priors](results/rar_fire_figure_1795292/j124433.png)

Positive values indicate that QUMOND predicts a higher circular
speed. Horizontal offsets separate markers at each radius. The
actual positions are 0.5, 1.5 and 2.5 beam widths. Filled blue points
are hosts within 0.3 dex of the stellar mass proxy at the median
distance. Open symbols are controls outside this window. The NFW
diamonds include the halo mass and concentration draws. Intervals
for fixed simulated hosts reflect distance variation only. The
[calculation](results/rar_fire_suite_1795288/) repeats all entries
for m11i and NFW from job 1795267 before drawing the figure.

## What can these haloes reproduce?

With the constant SFR prior, m11i and m11e fall within the stellar
mass window at the median distance. The same 4096 distances give
the following median paired differences for J124433−021916, in km/s.

| Halo | 0.5 beam | 1.5 beams | 2.5 beams | Median maximum fractional difference at the outer two radii |
| --- | ---: | ---: | ---: | ---: |
| m11i | −2.91 | +6.00 | +18.31 | 20.22% |
| m11e | −18.56 | −14.06 | +2.37 | 21.21% |
| Conditional NFW | −19.77 | −4.51 | +10.85 | 15.47% |

The middle ring changes sign between m11i and m11e. This persists
when restricting the distance draws separately to the stellar
mass window (+6.07 and −13.17 km/s, with 3868 and 2807 draws).
Under the formed mass prior **none** of the five hosts falls inside
the window at the median distance. The conclusion thus depends on
which stellar population model we adopt.

None of the five unscaled profiles or the NFW draws matches all
three radii to within 5% in any sampled distance draw under either
prior. This statement includes the unresolved half-beam ring. If
we drop the first ring and remove one overall velocity normalization,
the median maximum discrepancy falls to 6.55% for m11i and 10.90%
for m11e under the constant SFR prior. m11d comes closer in shape
(2.85%) but differs from the stellar proxy by +0.68 dex. We do not
choose an analogue by minimizing a velocity difference.

The [free spherical fit](results/rar_p2_map_rar_1795199/README.md)
admits an exact match. The five examples show why this freedom
matters. They do not determine its probability in ΛCDM. Their
baryonic assembly histories differ from the history of J124433.
All of these predictions concern intrinsic circular speeds. The
two outer radii provide only one shape constraint after rescaling.
A population test needs more mass-matched haloes, resolved profiles
through the beam, independent distance and stellar mass information,
and a model of noncircular motions. We did not inspect the observed
rotation speeds.

## Can the same halo reproduce all three velocities?

[Grammar 1795479](results/rar_fire_joint_1795479/joint.csv) compared
the first moments along the line of sight at 0.5, 1.5 and 2.5 original
beam widths in J124433−021916. We used the same distance and the same
halo at every offset within a draw. We checked the 16th, 50th and 84th
percentiles of the two predictions and their paired differences against
[1795303](results/rar_fire_beam_1795303/README.md). The calculation
uses photometry and H I surface densities. No observed velocities enter
the comparison. Gas pressure is omitted in this test.

Write x = v_halo / v_Q at each offset, including the baryonic force in
v_halo. The fixed prediction has maximum fractional error max |x − 1|.
For a shape comparison we multiply all halo velocities by one factor
2 / (max x + min x). The extreme errors then have equal magnitude and
opposite sign. The minimum maximum error is (max x − min x) / (max x + min x).
This adjustment diagnoses shape. It does not describe a new halo mass
or a self-consistent change in inclination.

For the constant star formation rate prior and the 30 arcsec beam,
the [individual counts](results/rar_fire_joint_1795479/comparison.csv)
for the 4096 conditional NFW draws are 258, 1686 and 527 within 5%
of QUMOND at the three offsets. No draw meets this tolerance at both
outer offsets or at all three. The smallest maximum error at three
offsets is 13.68%. In contrast, 18 draws agree to 5 km/s at all three.
The inner velocity is small, so even a modest difference can be large
in fractional units. These tolerances illustrate sensitivity to the
choice of statistic. Neither is a likelihood or a detection threshold.

| Model and offsets | Draws | Median fixed error | Median shape error | Draws within 5% after rescaling |
| --- | ---: | ---: | ---: | ---: |
| NFW, all three | 4096 | 24.46% | 17.04% | 0 |
| NFW, outer two | 4096 | 14.04% | 7.51% | 5 |
| m11i, all three | 3868 | 20.91% | 9.25% | 0 |
| m11i, outer two | 3868 | 20.91% | 5.12% | 1715 |
| m11e, all three | 2807 | 32.32% | 16.26% | 0 |
| m11e, outer two | 2807 | 12.77% | 8.36% | 0 |

The table imposes the ±0.3 dex stellar mass window independently for
each FIRE host. The broader comparison uses all five hosts with no
mass cut. None of the unscaled profiles meets the 5% criterion at
all three offsets under either stellar prior. With a free scale,
m11d reaches a median error of 2.04% for the constant SFR prior.
Its stellar mass is too high by 0.68 dex at the median distance.
The small set of simulated profiles does not give a population rate.

Halving the beam axes at the same sky positions raises the median
maximum NFW error from 24.46% to 44.86% and the median maximum
absolute difference from 10.14 to 13.76 km/s. Doubling the radial
sampling shifts the latter median by less than 0.001 km/s. This
experiment keeps the input map fixed. It cannot supply missing
structure below the original resolution. Masking emission beyond
three original beam widths, while holding gravity fixed, reduces
the 30 arcsec median to 9.50 km/s. The test does not constrain
the unmeasured stellar profile.

The large change for m11i on dropping the inner offset makes the
central beam response a priority. With only two outer velocities
and one normalization there is a single shape constraint. The
calculation cannot establish a local feature or favour either
gravity model. A comparison with data requires correlated velocity
errors, pressure support and noncircular motions.

### Figures and table keys

[Two or three offsets](results/rar_fire_jplot_1795489/offsets.pdf)
uses the samples in the table. The [beam comparison](results/rar_fire_jplot_1795489/joint.pdf)
uses all 4096 draws for each halo, including those outside the
stellar mass window. The left panels use the predicted velocities.
The right panels allow a single velocity factor per draw. Symbols
show medians and bars span percentiles 16 to 84 across the draws.
Dotted lines mark 5%. The plotted draws are correlated across
models and offsets and do not represent independent galaxies.

In [joint.csv](results/rar_fire_joint_1795479/joint.csv), `fine`
uses the finer force mesh and original beam. The suffixes 16, 50
and 84 denote percentiles. The columns `fixed` and `shape` give
fractions, `scale` gives the multiplier on the halo prediction and
`max_kms` gives a speed difference in km/s. The `raw` columns
refer to the projected velocities before beam convolution.
`hit5` and `shape5` count draws that meet the 5% condition.
`max_kms5` counts draws that meet the 5 km/s condition without
rescaling. The `half_beam` and `half_finer` cases both use the
same original sky offsets. They differ in the radial quadrature.
`within_stars` suppresses only H I emission outside the last
measured stellar annulus. It leaves the input forces unchanged.

## Pressure and noise in the annular velocities

We used the [dense field solutions](results/rar_fire_beam_1795303/profile.csv)
at the same fixed sky position and inclination. Here the measured quantity
changes. The earlier calculation sampled the major axis. In this test we
use pixels within three elliptical annuli, each one beam wide. We use the
integrated brightness and channel count maps to fix the spatial support.
We use no observed H I velocities. The test measures how well an idealized
observation could separate the predictions for this particular target.

We reconstructed the selected H I profile and checked it against the one
that generated both fields. Within each annulus the weight is proportional
to cos θ minus its brightness-weighted mean. We normalize with the beam-convolved brightness times the
squared centred cosine. A velocity field proportional to the cosine
on the final sky pixels would give unit response at unit amplitude. A constant
velocity cancels. The calculation convolves the line emission with the
measured beam and averages over pixels. Direct convolution and the
equivalent weighted sum on the source grid agree. The first trial 1795499
stopped because the spectral response table included one extra positive
velocity. The corrected table samples −500 to +500 km/s at 0.5 km/s
intervals. It passes the odd-symmetry check. This table describes the line
centres. The separate, fixed integration window extends to the first
channel centre at or above 200 km/s on each side.

Both models use the same dispersion (7, 10 or 13 km/s) and a shared
systemic offset with standard deviation 5 km/s for each draw. We add
σ² d ln Σ_HI / d ln R to the squared circular speed. We smooth the density
with a Gaussian of one profile interval before differentiation, excluding
the artificial outer taper from the pressure gradient. A control keeps
the spectral broadening but removes this correction. Where the corrected
squared speed is negative, the projected rotation is set to zero. We drop
a draw for both models if such cells contain more than 0.1% of the
emission in either run. For FIRE we require the entire emitting area to
fall inside the clean outer radius. We interpolate the innermost 10 pc
mass bin at constant density.

We integrate the Gaussian profile over channels, apply Hanning smoothing
and use the same spectral response in both noise scenarios. The first
noise model uses independent channels and a spatial correlation width
equal to the beam. The second uses Hanning correlations between channels
and the spatial autocorrelation of the beam. The two scenarios thus
change both correlations. We propagate the catalogue rms through the
fixed weights, including covariance across annuli. These are conditional
noise assumptions. Neither model measures the covariance of a real cube.

For each comparison we average the Gaussian likelihood over a reference
set of draws and both possible receding sides, with one sign per galaxy.
We use disjoint draws to generate mock observations. The two gravity
labels have equal weight. The forced choice selects the higher likelihood.
We separately record correct and wrong decisions with a likelihood ratio
of at least ten. The same random variates serve both labels, noise scales
and ring selections. These fractions describe the assumed predictive
distributions. They do not measure a real detection significance.

### What the noise allows

[Job 1795507](results/rar_fire_cube_1795507/forecast.json) used 38,
108 and 185 pixels in the three annuli. The catalogue rms after flux
correction is 2.119 mJy per beam. The integration extends to ±200.39
km/s with a channel spacing of 3.929 km/s. The predicted errors on the
dipoles are 4.55, 4.79 and 6.33 km/s for independent channels and
7.36, 9.36 and 12.73 km/s for the broader, correlated model.

Under the constant SFR prior, the [median QUMOND minus NFW dipoles](results/rar_fire_cube_1795507/velocities.csv)
are −5.29, −1.95 and +7.74 km/s after pressure support. The median
changes from pressure alone are −0.18, −0.43 and −0.84 km/s in
QUMOND and −0.16, −0.43 and −0.97 km/s in the NFW model. No draw
failed the negative streaming speed cut. Three m11i draws in the
stellar mass window exceeded the clean halo radius somewhere in
the full emitting area. We used 3865 draws for m11i, 2807 for m11e
and 4096 for NFW. These hosts are separate examples. We assign no
relative abundance to them.

For each test we used 1024 reference draws and 1024 independent test
indices per input label. The [table](results/rar_fire_cube_1795507/test.csv)
gives the results for each input label separately. The following
percentages average the two correct classification rates for the
constant SFR prior and the broader, correlated noise model.

| Halo | Three rings | Outer two | Three, half rms | Three, quarter rms |
| --- | ---: | ---: | ---: | ---: |
| NFW | 70.7 | 68.1 | 85.3 | 97.6 |
| m11i | 71.8 | 71.8 | 85.1 | 95.5 |
| m11e | 73.2 | 71.0 | 88.1 | 98.7 |

For NFW, dropping the pressure correction changes 70.7% to 70.8%.
With independent channels and a narrower spatial correlation the
rate reaches 82.0%. The alternative stellar prior gives 72.9% in the
correlated case. Small differences among these finite trials should
not be used to select a model.

The [forced decisions](results/rar_fire_cplot_1795520/forecast.pdf)
hide the limited evidence in each spectrum. In the correlated case
with the nominal rms, only 39 of 1024 QUMOND examples and 38 of 1024
NFW examples favour the input by a [factor of ten or more](results/rar_fire_cplot_1795520/decisions.pdf).
Two and one examples respectively favour the wrong input that
strongly. The threshold is illustrative. Both labels use the same
idealized instrument model in training and testing. Reducing noise
at fixed beam and spatial mask is a sensitivity test. It does not
improve angular resolution, remove noncircular motions, or establish
how the actual cube noise behaves.

For this target the next observational priority is an independent
estimate of the noise covariance from emission-free data. A close
match or mismatch in fractional speed alone is insufficient. The
estimated gain from the inner annulus depends on the halo and is
much smaller in this experiment than the change in the fraction
of draws inside the earlier 5% tolerance.

## Noise estimates from other WALLABY fields

[Grammar 1795532](results/rar_fire_sky_1795532/placements.csv)
registered placements from two-dimensional channel counts in the
NGC 4636 TR1 release. The same optical centre, brightness weights and
331 pixels reproduce the two analytic covariance matrices above.
We excluded the target lists and required at least 0.25 degrees from
their registered positions in this release. Nine of 69 cutouts fit
the aperture at least two beam widths from any selected emission
pixel without a rotation. Six have catalogue quality flag zero.
We used all six. We never requested the J124433 spectral cube.

[Grammar 1795536](results/rar_fire_off_1795536/fields.csv) fetched
the six public control cubes from CADC, checked the grid against the
channel count image and extracted only pixels outside those margins.
The table lists the URLs and hashes. We used the most distant aperture
and added disjoint copies in row order, giving 20 placements. The
off-source rms ranges from 0.977 to 1.028 times the control catalogue
rms. We divided each field by its own catalogue noise and applied the
corrected J124433 rms once. We used equal weights per field. Adjacent
placements and overlapping spectral windows are not independent.

We estimated the covariance between the three weighted dipoles at
each channel separation. Each term contributes the estimated matrix
times the inner product of the overlapping velocity weights. Positive
lags also contribute the transpose. A constant spectral baseline
cancels exactly in the symmetric first moment. Truncating the sum over
lags can break that cancellation. For the outer annulus the uncentred
estimate rises from 9.52 to 16.30 km/s as the maximum lag increases
from 2 to 12 channels.

[Grammar 1795544](results/rar_fire_blank_1795544/summary.json)
reproduced the control hashes and lag matrices. We subtracted the mean
of each dipole across its channels before estimating lags. We verified
on every available window that this leaves the direct first moment
unchanged. The corresponding outer rms estimates are 6.05 and
6.41 km/s. Subtracting a sample mean can itself bias the estimated
correlation. We checked both methods against the direct moments below,
using the same fields within each row. The entries are rms in km/s
in order of increasing radius.

| Channels | Fields | Direct | Centred, through lag 2 |
| --- | ---: | --- | --- |
| 51 | 6 | 1.68, 1.88, 2.24 | 1.59, 1.69, 2.10 |
| 73 | 6 | 2.33, 3.16, 3.45 | 2.72, 2.89, 3.61 |
| 103 | 3 | 3.46, 6.17, 5.09 | 4.41, 4.62, 5.30 |

The [forecast](results/rar_fire_blank_1795544/sensitivity.csv) uses
the constant SFR prior, Gaussian noise and the same held-out mock
signals. It reproduces both analytic comparisons. For QUMOND versus
NFW the six-field centred estimate through lag 2 gives 81.0% correct
forced decisions with three annuli and 77.2% without the inner one.
The three-annulus rates are 81.4% through lag 4, 81.5% through lag 12,
75.0% without centring at lag 2 and 83.7% with the three-field direct
matrix. With the centred lag-2 matrix, only 32.3% of QUMOND inputs
and 27.5% of NFW inputs yield ten-to-one or stronger evidence in the
correct direction. The wrong label reaches that threshold in 1.0%
of each set. Noise in the actual target region may differ. None of
these point estimates is an observational model preference.

The archive named `observed.npz` in 1795544 contains only the
off-source control dipoles, synthetic model pairs and draw indices.
No target velocity information enters the file.

## Which part of the radial signal separates the models?

[Grammar 1795636](results/rar_fire_shape_1795636/rates.csv) separated
the amplitude of the three dipoles from their relative values at
different radii. We used the original split of 1024 reference and
1024 test draws per label for each pair. The calculation reproduced
the previous Gaussian scores for all three pairs with the pooled
covariance. The simulated galaxy contributes its spherical dark
matter profile only. The stellar prior assumes a constant SFR.

For each of the three fields with at least 103 channels we estimated
the covariance from the other five fields. We used the centred lag
estimate through lag two. We transformed each synthetic vector by the
inverse Cholesky factor of this covariance. Its length then measures
the expected signal to noise ratio. We tested two changes to the
noiseless reference and test vectors before adding noise.

* For equal amplitude we set all lengths to the pooled median of the
  two reference labels within the comparison. This preserves the ratios
  of the three entries in the original velocity coordinates.
* For equal profile we put all signals on the same axis, the normalized
  mean of the reference unit vectors. Each signal kept its own length.

For each test we added the same noise samples from the omitted
field and marginalized over the sense of rotation. The noise
samples use the [actual blank windows](results/rar_fire_shape_1795636/folds.csv).
The scoring function assumes Gaussian noise. The ranges below
span the three fields and use equal weights for the two labels.

| Comparator | Original accuracy (%) | Equal amplitude (%) | Equal profile (%) |
| --- | ---: | ---: | ---: |
| NFW | 73.8–97.1 | 74.6–96.6 | 56.2–56.8 |
| m11i | 86.6–89.7 | 69.0–75.2 | 81.0–87.5 |
| m11e | 74.3–90.7 | 74.6–99.0 | 64.0–71.8 |

As an independent geometric check, the squared distance between
signals of lengths a and b and unit directions u and v equals
(a − b)² + ab ‖u − v‖². The [second term](results/rar_fire_shape_1795636/geometry.csv)
accounts for 62–63% of the summed squared separation for NFW,
12% for m11i and 73–75% for m11e in the three tests. Relative
dipole amplitudes distinguish QUMOND from NFW much better than
the overall amplitude does. The reverse holds for m11i. With only
three annuli these differences can come from a broad radial trend.
They do not isolate a local feature in the rotation curve.

We had just 76, 76 and 34 overlapping windows. Reusing each window
with different synthetic signals does not create independent noise
measurements. The ranges are sensitivity checks, not confidence
intervals. Neither transformation is a fit to observed velocities.

## Can the wrong halo make a mock galaxy appear to favour QUMOND?

[Grammar 1795648](results/rar_fire_mixture_1795648/summary.csv)
found 2804 common draws that passed all three halo cuts. We checked
that the QUMOND predictions agreed at matching indices. We randomly
selected 1024 reference and 1024 disjoint test indices with seed
20261221. All four models used those same indices. Each of the three
noise fields contributed equally. Within a field each model received
the same noise samples and rotation signs. Each mixture averages the
likelihoods of the indicated halo models with equal weights. This
exercise tests a choice of alternatives. It provides no estimate
of the abundance of these profiles in ΛCDM.

The table gives the percentage of simulations with a likelihood
ratio of at least ten in favour of QUMOND. The first column of
rates is the recovery rate for genuine QUMOND mocks. The last
three columns are false positive rates. All use three annuli.

| Halo comparator | QUMOND input | NFW input | m11i input | m11e input |
| --- | ---: | ---: | ---: | ---: |
| NFW | 32.0 | 0.8 | 0.1 | 2.7 |
| m11i | 64.2 | 28.6 | 0.1 | 64.4 |
| m11e | 41.2 | 16.3 | 63.1 | 1.3 |
| Both FIRE profiles | 32.0 | 1.3 | 0.3 | 2.8 |
| All three | 30.7 | 0.9 | 0.2 | 2.5 |

When m11i was the only halo alternative, m11e produced strong
support for QUMOND as often as QUMOND itself. The false positive
rate was 62.8–65.6% across the [three fields](results/rar_fire_mixture_1795648/cross.csv).
With the roles reversed, it was 60.6–67.0%. The NFW comparator
performed substantially better on both simulated haloes under
these conditions. Its performance on other haloes is unknown.

With all three alternatives the generating halo was always in the
comparison set. The accuracy averaged over QUMOND and the equally
weighted halo class was 86.0%. Omitting the half-beam annulus reduced
this to 78.2%. The fraction of m11e signals that favoured QUMOND by
at least ten to one rose from 2.5% to 7.5%. The half-beam aperture
depends strongly on the assumed beam and inner mass distribution.

For the independent galaxy test we should check how often a halo
outside the reference set produces a false preference for QUMOND.
This requires more simulated galaxies selected without using
their rotation speeds. These two FIRE examples expose the risk of
choosing a single analogue. They cannot calibrate the false positive
rate for the halo population. The target velocity data remain blind.

![False preference for QUMOND by at least ten to one](results/rar_fire_crossplot_1795657/confusion.png)

[Grammar 1795657](results/rar_fire_crossplot_1795657/confusion.pdf)
verified the counts and averages from all 120 field comparisons.
Each column fixes the halo that produced the synthetic signal. Each
row compares QUMOND with a different choice of halo predictions.
Darker cells indicate more frequent false preferences for QUMOND.

## Test on a halo outside the previous comparison set

We selected the remaining m11 host from the same FIRE-2 Core
release by file availability. The [four parts of m11q](https://users.flatironinstitute.org/~mgrudic/fire2_public_release/core/m11q_res880/output/snapdir_600/)
require a joint mass census. We did not use the galaxy's rotation
curve to choose it. Job 1795670 hit the limit on metadata reads
while querying the compressed storage size. [1795679](results/rar_fire_qprobe_1795679/metadata.json)
omitted that query and verified all four headers and the total
particle counts. The 129,840,464 high-resolution dark matter
particles span the full volume. Wetzel et al. (2023), Table 1,
give 3.7 × 10⁸ M☉ for the stellar mass. This provisional value
falls within 0.3 dex of 1605 of 4096 photometric draws under
the constant SFR prior and 3858 under the formed mass prior.
The median offset under the first prior is −0.339 dex. This
galaxy would fail a cut on that median alone.

Job 1795685 (a77de7ca) measures the star, gas and dark matter
profiles across the chunks and applies the original mass, centring,
particle count and contamination checks. It must use measured
stellar mass for selection. Job 1795691 (fd7312e0) depends on its
success. It uses the unchanged 1024 reference draws of 1795648
for the constant SFR comparison. No m11q signal enters that
reference set. We drop those indices from the m11q test sample.
The host and distance distribution can both differ in this test.

For a second comparison we split the draws inside the m11q mass
window for each prior and use just QUMOND and conditional NFW
as reference models. The three inputs for testing are QUMOND,
NFW and m11q. No weight is assigned to m11q in either reference
model. The profiles supply only spherical dark matter masses.
The observable remains a mock of J124433 with the same gas map
and three off-source noise fields. The split therefore tests a
new halo profile, not an independent observed galaxy.

## The fourth file completes the mass census

[Grammar 1795685](results/rar_fire_qmass_1795685/host.json)
read 4,595,456,567 bytes from the four snapshot files. It checked
the particle counts across all files. Within 174 kpc the total
mass is 1.6355 × 10¹¹ M☉. The volume contains 35,581,560
high-resolution dark matter particles, 7,386,250 gas elements and
764,334 star particles. The nearest low-resolution particle is
463.6 kpc from the centre. We exported the spherical profiles
through 50 kpc. The position of the stellar centroid within 2 kpc
differs from the adopted centre by 50 pc.

Ninety per cent of the stellar mass inside 20 kpc is 3.7298 ×
10⁸ M☉. Using this mass gives 1648 eligible distances under the
constant SFR prior and 3850 under the formed mass prior. The
median offsets are −0.335 and +0.066 dex, respectively. The
first comparison therefore samples a restricted part of the
distance distribution. Particle counts and contamination checks
cannot establish force convergence.

## How often does m11q mimic QUMOND?

[Grammar 1795691](results/rar_fire_qtest_1795691/aggregate.csv)
held m11q out of the halo alternatives. The frozen reference uses
the same 1024 draws as 1795648. Of the 1648 mass matches, 133 had
already entered that reference. We tested the remaining 1515.
Only 227 of these also satisfy the original common cuts on the
other hosts. Each table entry averages the rates from the three
control fields with equal weights.

The input for every row below is m11q. We report the percentage
that favours QUMOND under forced choice, and the percentage for
which the likelihood ratio reaches ten in either direction.

| Alternative to QUMOND | Select Q | ≥10 for Q | ≥10 for halo | ≥10 for Q, outer two only |
| --- | ---: | ---: | ---: | ---: |
| NFW | 29.4 | 3.4 | 12.8 | 5.4 |
| m11i | 54.1 | 19.2 | 8.4 | 19.4 |
| m11e | 59.3 | 21.3 | 9.0 | 25.4 |
| m11i and m11e | 39.5 | 6.6 | 9.5 | 6.6 |
| All three | 33.8 | 5.4 | 11.4 | 6.1 |

Averaging over more profiles did not guarantee fewer false positives.
For the three alternatives together the [field rates](results/rar_fire_qtest_1795691/scores.csv)
of strong false support for QUMOND range from 0 to 11.5%.
In the same test, the NFW comparison recovered only 12.6% of
genuine QUMOND mocks at ten to one. A low false positive rate
alone can reflect low sensitivity.

When the NFW and QUMOND reference draws also come from the m11q
selection, 4.3% of m11q mocks and 19.6% of QUMOND mocks favour
QUMOND by at least ten to one under the constant SFR prior (824
tests per input per field). Under the formed mass prior these rates
are 8.6% and 46.7% (1024 tests). These trials change the reference,
the test signals and the noise assignments. The next comparison
holds the latter two fixed.

## Identical synthetic observations with two reference distributions

[Grammar 1795739](results/rar_fire_qpair_1795739/paired.json) found
754 test indices absent from both reference sets and present in
both test sets. We reproduced all 54 original NFW rates for the
constant SFR prior before taking the intersection. Each mock has
the same distance, pressure correction, sense of rotation and noise
in both evaluations. The median distances are 30.04 Mpc for the
original reference, 24.51 Mpc for the reference selected using
m11q and 24.41 Mpc for the common tests. Only 110 test draws pass
the original joint selection on the simulated hosts. Both reference
sets use the same QUMOND and NFW models. Their sizes and joint
distributions differ.

![Effect of reference selection on the same test signals](results/rar_fire_qpair_1795739/paired.png)

Each row contains [one pair per control field](results/rar_fire_qpair_1795739/paired.csv).
The table averages over fields for three annuli. All rates refer
to a likelihood ratio of at least ten in the indicated direction.

| Input | Original, Q (%) | Matched, Q (%) | Original, NFW (%) | Matched, NFW (%) |
| --- | ---: | ---: | ---: | ---: |
| QUMOND | 12.6 | 18.4 | 7.0 | 0.6 |
| NFW | 0.2 | 0.9 | 45.2 | 18.9 |
| m11q | 3.4 | 5.0 | 12.4 | 11.2 |

Matching improved the recovery of QUMOND and reduced the recovery
of NFW. For m11q the new reference moved 2.39% of the mocks above
the ten-to-one threshold for QUMOND and 0.75% below it. Only a
single simulated halo supplied these test profiles. These fractions
describe the combination of our distance draws and three noise
fields, not the fraction of galaxies that would give a false
preference. The comparison cannot separate distance from the
other properties selected along with distance.

## Would a separate distance measurement help?

We simulated an independent measurement of ln D by adding a normal
deviate with standard deviation 0.20, 0.10 or 0.05 to the log of
the true test distance. The draw of the standard normal variable
was fixed across precision settings and input labels. The two
gravity hypotheses use the same weights for the reference draws,
proportional to the likelihood of that synthetic measurement. A
common normalization cancels from the likelihood ratio. The zero
entry in the log_error column denotes no external measurement.
All dipoles and noise realizations are the same as in 1795739.

We report effective sample sizes from the distance weights alone,
1 / Σ wᵢ² for normalized weights. They indicate when reweighting
leaves little support. They cannot show that the selected prior
covers the true distance or that a simulation is a good analogue.
No observed distance constraint was added to the galaxy data.

The initial attempt 1795750 wrote the rates and weight diagnostics,
then stopped because the requested output name aggregate.csv was
already used for a read-only input. We preserved the original file.

[Grammar 1795761](results/rar_fire_qdist_1795761/distance_summary.csv)
wrote a distinct summary and reproduced both individual tables
from 1795750 byte for byte. It also reproduced the rates with
no external measurement for every field, input and aperture set
from 1795739.

| Reference | σ(ln D) | Q recovered (%) | NFW recovered (%) | m11q favours Q (%) |
| --- | ---: | ---: | ---: | ---: |
| Original | None | 12.6 | 45.2 | 3.4 |
| Original | 0.20 | 13.5 | 41.8 | 4.3 |
| Original | 0.10 | 15.3 | 38.0 | 5.2 |
| Original | 0.05 | 16.6 | 34.1 | 5.8 |
| Matched | None | 18.4 | 18.9 | 5.0 |
| Matched | 0.20 | 18.5 | 20.0 | 5.0 |
| Matched | 0.10 | 18.9 | 21.2 | 5.2 |
| Matched | 0.05 | 19.6 | 22.9 | 5.0 |

Here recovery requires a likelihood ratio of at least ten for the
generating model against the other reference model. The last column
uses the same threshold for QUMOND against NFW with m11q as input.
All rows use three annuli. At σ(ln D) = 0.05 the [median effective
sample size](results/rar_fire_qdist_1795761/support.csv) is 165 for
the original selection and 423 for the matched selection. In 1.3%
of the matched trials fewer than 20 draws contribute effectively.
The minimum is 1.13. The tails are poorly sampled. Even the most
precise distance scenario cannot resolve the ambiguity between
these halo profiles on its own. This is a forecast with a single
set of simulated distance errors for one target and three control
fields. It does not calibrate the evidence for the real galaxy.

## A radial contrast that accounts for the beam

There are only three entries in a mock velocity vector
for WALLABY J124433. A difference between the inner and outer dipoles
can come from a change in amplitude or a smooth radial gradient.
We therefore ask how much information would survive if each model
could change its offset and linear trend in rotation speed.

We pass two profiles through the spatial response. The first has
unit rotation speed. The second rises linearly with angular radius
in beam units. Each includes the line-of-sight projection, H I
brightness, beam convolution and fixed aperture weights. We verify
the response by both direct convolution and the adjoint method.
The unique contrast perpendicular to both columns has its middle
coefficient set to one. In the limit of full spectral coverage it
annuls both profiles. We measure the change from channel sampling
and the finite velocity window separately. The contrast acts on the
mean azimuthal streaming speed after pressure support. It does not
measure a second derivative of the gravitational potential.

For each pair of predictions and each of three control fields, we
divide the absolute contrast difference by its noise standard
deviation from the other five fields. We check this separation
against a least-squares fit of both nuisance profiles after whitening.
We also measure the separation with neither profile removed. In
Gaussian noise with equal odds and a known signal pair, a separation
d gives a probability Φ(d/2) of choosing the correct input. We
also apply the same midpoint rule directly to all the noise windows
from the omitted field. These calculations assume known rotation
sense and exact nuisance draws, including gas dispersion, stellar
mass and distance. Their success rates cannot be interpreted as
evidence from the target or as a survey completeness estimate.

[Grammar 1796144](results/rar_fire_qcontrast_1796144/design.json)
gives weights (−0.903, 1, −0.379) from the inside out. The usual
(−0.5, 1, −0.5) has a response of 0.109 to a unit constant speed
and −0.0286 to a unit linear rise per beam. This matters because
the inner dipole responds least to a constant speed. The [radial
response](results/rar_fire_qcontrast_1796144/kernel.csv) changes
sign twice and spans several beam widths.

| Alternative | Simple difference | After projection | Gaussian accuracy before | Gaussian accuracy after |
|---|---:|---:|---:|---:|
| NFW | 2.83 | 0.083 | 81.5–82.4% | 50.43–50.44% |
| m11q monopole | 3.19 | 0.766 | 78.1–78.8% | 53.37–53.43% |

The [first two columns](results/rar_fire_qcontrast_1796144/contrast.csv)
give median absolute differences in km/s over 754 paired draws with
pressure support. The [accuracy ranges](results/rar_fire_qcontrast_1796144/separation.csv)
span the three covariance estimates. The projected noise ranges
from 4.44 to 4.51 km/s. The withheld windows have rms values of
4.96–6.33 km/s. They give 50.0–51.3% accuracy for NFW and
50.0–52.2% for m11q after projection. Windows overlap and the fields
are few. The finite bandwidth changes the differences by less than
1e−10 km/s. Without pressure support the projected medians are
0.080 and 0.749 km/s. With this beam the three dipoles mainly
distinguish smooth velocity trends. These data cannot establish a
distinct local response to a gas ring.

### Would a narrower beam be sufficient?

[Grammar 1796153](results/rar_fire_qresol_1796153/sampling.csv)
kept the brightness model, taper, sky footprint, pixels, velocity
profiles and trial indices fixed. We changed the beam along both
axes, preserving its orientation and axis ratio. We fitted the
two smooth profiles in each new set of annuli. Six annuli thus
give four independent combinations after projection. We used the
full spectral moment and verified the original spatial response,
noise covariances and median differences at the native beam.

For the narrower beams we lack measurements of the noise. We used
the two analytic prescriptions for correlated sky noise and
spectral sampling defined above. The table gives the accuracy
expected for QUMOND against NFW with the correct pair of profiles
and equal prior probabilities. Ranges span those two prescriptions.

| FWHM (arcsec) | Annuli | Fixed rms in Jy/beam | Fixed brightness sensitivity |
|---|---:|---:|---:|
| 30.13 | 3 | 50.33–50.43% | 50.33–50.43% |
| 22.59 | 4 | 50.45–50.64% | 50.81–51.13% |
| 15.06 | 6 | 50.56–50.87% | 52.26–53.49% |

At half the beam width, keeping the same brightness sensitivity
requires one quarter of the original rms in Jy/beam. In this more
favourable case QUMOND against the m11q monopole gives 55.9–60.9%.
The narrowest beam spans only 2.5 pixels along its minor axis.
These forecasts cannot include small-scale gas structure absent
from the input profile. They give little support for making this
particular galaxy a decisive test of localized features solely by
narrowing the beam.

![Mock rotation profiles and radial contrast](results/rar_fire_qfigure_1796160/contrast.png)

[Grammar 1796160](results/rar_fire_qfigure_1796160/contrast.pdf)
shows the response in bins one eighth of a beam wide. Each line
connects the results for the same control field with all dipoles
and with just the scalar contrast. The dashed line gives chance
performance. The m11q comparison here uses the spherical profile.

## How much does the spherical halo assumption matter?

We use the same m11q host as in the test with an unseen halo. We
choose the three principal axes of the stellar second moment about
the adopted centre within 5 kpc. The short axis is the normal to
the flattest plane by this definition. The other two orientations
test sensitivity to alignment. No measured rotation or angular
momentum sets these axes. None of the three planes necessarily
supports circular orbits.

For each normal we compute the azimuthal mean of the inward radial
acceleration in that plane. Let μ be the cosine of the angle between
a particle position and the normal. A particle of mass m at radius
r contributes the following term to R² g / G for even order ℓ.

* For r ≤ R the term is m (ℓ + 1) (r/R)^ℓ Pℓ(0) Pℓ(μ).
* For r > R it is −m ℓ (R/r)^(ℓ+1) Pℓ(0) Pℓ(μ).

Averaging over azimuth removes the other spherical harmonics.
Differentiating the interior and exterior expansions of the
Newtonian potential gives the opposite signs above. We accumulate
the two radial moments separately on the same 10 pc grid as the
original mass census. The monopole recovers the enclosed mass.
The higher terms change the force and are never used for mass
selection. We include high-resolution dark matter within 174 kpc
and omit tides from more distant material.

An independent calculation sums the azimuthal integral for each
particle at five radii. It uses complete elliptic integrals and
Plummer lengths of 20 and 40 pc to regularize near encounters.
These tests do not duplicate the native force kernel. We check the
integrals against direct angular quadrature for isolated particles,
including one exterior to the test ring. The three quadrupole
corrections must sum to zero at each radius.

[Grammar 1796134](results/rar_fire_qring_1796134/forces.csv) used
454,538 stars to define the axes and 35,581,560 high-resolution
dark matter particles for the field. The table gives the change in
the mean inward dark matter acceleration relative to the monopole,
using all even orders through 32. Each row describes one orientation
of the same system.

| Stellar axis normal to the plane | 1 kpc | 3 kpc | 6 kpc | 12 kpc | 20 kpc |
|---|---:|---:|---:|---:|---:|
| Short | −16.26% | −8.19% | −2.18% | +1.03% | +2.44% |
| Middle | −3.23% | −1.10% | +0.29% | +1.06% | +1.26% |
| Long | +18.99% | +6.89% | +1.41% | −1.67% | −2.12% |

Across the 15 samples, raising the highest order from 16 to 32
changed the inferred force by less than 0.15%. The order-32
expansion and the direct sum at 20 pc differ by less than 0.51%.
Doubling the regularization length changes the direct sum by less
than 0.42%. These checks do not establish convergence at smaller
radii. The orbital response to nonaxisymmetric forces and changes
in the host in response to the new baryons are outside this test.

### Does orientation change the preference for QUMOND?

[Grammar 1796137](results/rar_fire_qplane_1796137/plane_means.csv)
changed only the mean radial dark matter force supplying the m11q
test signal. Neither hypothesis includes m11q in its reference
draws. The same 754 indices enter all orientations and both
reference sets. Each of three control fields supplies the same
noise and rotation signs across orientations. We reproduced the
original QUMOND, NFW and spherical m11q rates before interpreting
the new rows. Reference selection has the meaning defined in
the comparison of identical synthetic observations above.

| Plane normal | Original reference | Matched reference | Matched range across fields |
|---|---:|---:|---:|
| Spherical monopole | 3.40% | 5.04% | 0–9.95% |
| Short axis | 4.82% | 6.76% | 0–13.79% |
| Middle axis | 3.98% | 5.35% | 0–10.61% |
| Long axis | 2.48% | 3.49% | 0–7.03% |

The table gives the fraction of m11q mock observations favouring
QUMOND over NFW by a likelihood ratio of at least ten, with all
three apertures. The fractions at orders 16 and 32 agree. With the
matched reference, 39 of 2,262 paired trials crossed this threshold
upward for the short axis and none crossed downward. For the long
axis 35 crossed downward and none crossed upward. These repeated
trials share one halo and one gas profile. The [field results](results/rar_fire_qplane_1796137/plane_scores.csv)
show substantial variation between the three sets of noise windows.

The [emission samples](results/rar_fire_qplane_1796137/response_delta.csv)
span 0.146–17.785 kpc. Neither the circular speed nor the pressure
correction required clipping in the m11q trials at order 32. The
median shifts in the three dipoles are −0.92, −0.79 and −0.14 km/s
for the short axis. They are +0.74, +0.53 and −0.10 km/s for the
long axis. The angular distribution of the halo matters even for
an azimuthal mean. An assessment of independent galaxies requires
physically selected orientations and a distribution of haloes.
The three principal planes test sensitivity to this choice.

## Comparing the other WALLABY profiles without opening the velocity data

We selected the seven objects with catalogue quality flag 0 and
inward QUMOND accelerations at all original ring centres. This is
an eligibility screen for a circular-speed comparison. It excludes
J125956, for which two inner rings fail that condition, and two
objects with flag 4. J124433 is included as a calculation check.
These data have already informed method development. They are not
a fresh confirmation sample.

[Grammar 1796178](results/rar_p2_seven_1796178/selection.csv)
recovered each H I smoothing choice from the existing analysis with
one galaxy omitted. The solver uses the observed stellar and gas
profiles to compute Newtonian and QUMOND accelerations every 1/64
of a beam. We changed the mesh from 256 to 512 cells per axis at
fixed box size, scale heights and outer taper. The baseline results
match the earlier ring centres. The fine mesh reproduces the
J124433 radial profiles for both stellar priors. At the sampled ring
centres the largest relative change in QUMOND acceleration was
3.59%. This is a sensitivity across two meshes. It does not bound
the error in differences between adjacent rings.

The NFW calculation uses the previous 4,096 joint draws per prior
for distance, halo mass and concentration. The conditional haloes
do not include satellite stripping. Five targets are classified as
satellites in the prior tables. J103523 and J104016 share a group.
QUMOND assumes isolation. A comparison with a halo from a matched
hydrodynamic zoom would require a separate prediction.

### Separating the models in the same observable

[Grammar 1796188](results/rar_p2_radial_1796188/controls.csv)
projected the two streaming speeds through the measured beam,
inclination, brightness and sky mask for each galaxy. We assigned
the same velocity dispersion, systemic offset and distance to each
model in a pair. We used the full spectral first moment and added
a margin of six line dispersions and two channels to the largest
absolute line centroid. The [fixed-window tables](results/rar_p2_radial_1796188/rates.csv)
show why a narrow common window is problematic. At ±200 km/s only
62 and 17 draws out of 4,096 for J103523 meet this requirement for
the two priors. Rows marked all include out-of-window signals and
zero-filled negative squared speeds. They serve as diagnostics only.

We excluded a pair if the pressure correction gave a negative
squared speed anywhere on the emitting support in either model
or on either mesh. For J124531 this leaves 3,584 draws assuming
constant star formation and 2,705 assuming the formed mass proxy.
For J123636 the corresponding counts are 4,096 and 4,084. The
largest affected H I flux fractions were 0.0533% and 0.0242%.
All other targets have 4,096 admissible pairs for both priors.

The nominal width affects the noise covariance through the first
moment weights. We use the archived angular and spectral noise
prescriptions for this forecast. We recovered the previous
J124433 three-ring contrast and its conditional accuracy for the
original 754 draws. The analytic covariance for the full sample
is not an empirical noise measurement at every location.

### What is the most that combining the galaxies could achieve?

We choose a single half-width per galaxy by rounding the largest
required velocity up to the next channel. This includes both
stellar priors, all draws, both force resolutions and both gravity
models. We also examine a common ±360 km/s window. We scale the
noise from the squared first-moment weights and the prescribed
channel correlations. The calculations starting from ±200 and
±300 km/s must agree. Neither prescription uses target velocities.

For each galaxy, we whiten the difference between its paired
dipoles and project out the two beam responses to a constant and
a linear rise. Let dᵢ be the remaining length. Given the true
pair, known rotation sense, equal odds, Gaussian noise and
independent measurement errors across galaxies, the best classifier
has accuracy Φ(√Σdᵢ² / 2). We give this classifier the nuisance
draw even though an observer would have to infer it. As the draw
has the same law under both gravity hypotheses, concealing it
cannot improve the optimal expected accuracy. Concavity in Σdᵢ²
and Jensen's inequality give the upper bound Φ(√ΣE[dᵢ²] / 2).

This statement allows arbitrary dependence among the galaxy
parameters for the specified empirical marginal distributions.
In particular, it requires no factorization of distances within
a group. It assumes equal prior weights for the two model classes
and independent fields for the measurement noise. We condition
on the common valid draws within each galaxy. The bound does
not apply to the full spectra, alternative compression schemes,
different populations or the real survey without these assumptions.

The first submission 1796206 stopped before analysis because the
specified revision lacked the parent manifest. [Grammar 1796219](results/rar_p2_comb_1796219/joint.csv)
used the revision containing that manifest and checked the result
against the original projections before combining the targets.
There are 25 annular dipoles, of which 11 combinations survive
removing two smooth terms separately for each galaxy.

| Stellar assumption | Noise prescription | Individual windows | Common ±360 km/s | Largest contribution with individual windows |
|---|---|---:|---:|---|
| Constant SFR | Independent channels | 55.76% | 53.78% | J130235 (24.0%) |
| Constant SFR | Hanning correlations | 53.95% | 52.64% | J124350 (24.3%) |
| Formed mass | Independent channels | 55.28% | 53.87% | J104016 (31.6%) |
| Formed mass | Hanning correlations | 53.75% | 52.77% | J104016 (31.2%) |

The spatial covariance also changes with the spectral prescription.
[Contributions](results/rar_p2_comb_1796219/contributions.csv)
refer to the fraction of the sum of mean squared separations. With
individual windows the change in the upper bound between the two
meshes was at most 0.41 percentage points. Removing the pilot J124433
changes it by less than 0.02 percentage points. Keeping one galaxy
per group by dropping J103523 gives 53.47–55.53%. Dropping any
galaxy with an invalid draw for the respective prior leaves six or
five objects and gives 53.30–55.26%. Two centrals alone give
51.96–52.81%.

Under a uniform rescaling of the assumed noise, the rms amplitude
would have to fall by a factor of at least 5.8–8.9, depending on the
scenario, even to raise the bound to 80%. This is a necessary
condition for these dipoles and windows. It gives no guarantee of
such accuracy and makes no prediction of observing time. No single
target dominates in every scenario. These results motivate using
the spectral line shapes and independently resolved structure before
interpreting a preference from the overall normalization.

The [earlier single-object spectral calculation](results/rar_p2_dr2h_power_1779685/)
for J130235 used six projections per annulus and removed a quadratic
in intrinsic speed. Its estimated sample sizes assume independent
copies of that geometry. Neither its statistic nor its parent
population is the one considered here.

![Forecast for seven WALLABY galaxies](results/rar_p2_combfig_1796232/seven.png)

The [figure](results/rar_p2_combfig_1796232/seven.pdf) uses the
individual spectral windows. For each galaxy it shows mean accuracy
with the correct pair supplied. The last row gives the combined
upper bound. The endpoints are the two noise prescriptions, not
confidence intervals.

## What the H I line shape adds at fixed nuisance parameters

[Grammar 1796327](results/rar_p2_lines_1796327/comparison.csv)
uses the finer mesh. A fixed permutation selects 512 admissible
pairs per galaxy and stellar assumption from the previous experiment.
Both statistics use exactly those pairs and the same spectral
windows. Six odd weights supplement the first moment. Each subtracts
Gaussian weights at opposite velocities with dispersion 15 km/s
and centres from 15 to 115 km/s in steps of 20 km/s. The response
integrates the emission in channel bins and applies Hanning smoothing.
The spectral covariance propagates the weights jointly, including
their correlations with the first moment.

For each subpixel the response to a velocity difference is the
secant between the two model velocities. This gives the exact
difference for the tabulated profiles. The same response maps a
constant, a linear term and optionally a quadratic in intrinsic
streaming speed versus radius into the observables. We project out
these columns after whitening. This uses knowledge of both input
velocity fields. It does not refit nonlinear rotation curves to data.
Omitting the innermost measured annulus leaves light from the centre
in the beam. The [checks](results/rar_p2_lines_1796327/checks.csv)
give a maximum first-moment truncation error below 8e-10 km/s.
The statistic with the extra weights has at least the separation
of the first moment in all matched comparisons with all annuli.
The target velocity data remain unopened.

[Grammar 1796340](results/rar_p2_linesfig_1796340/joint.csv)
recomputed the moments from the saved pairs before applying the
same joint bound to each statistic. The ranges span both stellar
assumptions and both noise prescriptions.

| Statistic | Smooth terms removed through | Annuli | Conditional upper bound |
|---|---|---|---:|
| First moment | Linear | All | 53.77–55.79% |
| First moment and line shape | Linear | All | 93.56–99.48% |
| First moment and line shape | Linear | Omit first | 73.03–89.22% |
| First moment and line shape | Quadratic | All | 88.65–97.37% |
| First moment and line shape | Quadratic | Omit first | 62.92–78.74% |

![Conditional comparison for the same pairs](results/rar_p2_linesfig_1796340/seven.png)

The [figure](results/rar_p2_linesfig_1796340/seven.pdf) shows why
velocity compression matters. A high ceiling does not establish
achievable classification accuracy. The extra weights respond to
unresolved velocity gradients, including those in the central beam.
With Hanning correlations, a quadratic removed and the innermost
annulus omitted, the bound falls to 62.92–67.14%. Dropping the
largest remaining contributor within each scenario further reduces
it to 58.39–62.57%. The result calls for a blind injection and
recovery test that fits the nuisance parameters without supplying
the correct model pair. No observed preference or detection of
localized structure follows from this calculation.

## Blind recovery in simulated spectra

We split the 4096 raw indices before rejecting invalid pairs. The
split is shared across the two stellar priors. In each half we draw
1024 valid indices without replacement, shuffling separately for
each object. The first half supplies templates and the second half
supplies injections. A test draw never appears in the library,
including when we change the stellar assumption. These are new
draws relative to the library, not new galaxies. All objects entered
the earlier exploration.

The physical experiment predicts the streaming speeds of QUMOND
and Newtonian baryons plus NFW at every emitting subpixel. We also
construct two synthetic controls. For speeds u and v let m = √(uv).
We fit a quadratic in radius to ln(u/v), weighting by H I brightness
times m². We keep m fixed, and replace the log ratio by either the
quadratic or its residual before generating both spectra. In each
case the speeds are m exp(±contrast/2). The controls isolate smooth
and remaining fractional differences. Neither is a new gravity law.
A residual can include unresolved central structure, pressure
support and departures from a low-order fit, so it need not trace
a resolved feature in the baryon distribution.

We marginalize over the template library and both rotation senses
with equal weights. The classifier sees noisy dipoles, the appropriate
covariance and the two libraries. It gets no index, halo, velocity
dispersion, systemic offset, distance or rotation sense for the
injection. Both signs are equivalent under reversal of all odd
weights and the symmetric prior on systemic velocity. We hold
geometry and gas emissivity fixed. Gaussian noise is shared between
the two truth labels and the three experiments for each draw. We
use paired scores for the Monte Carlo standard errors. These errors
do not include sample variance, uncertainty in the template library
or uncertainty in the noise model.

[Grammar 1796357](results/rar_p2_bank_1796357/checks.csv) integrated
the finite channels for every case. Two smooth controls, one each
for J103523 and J104016 with constant SFR, exceeded the conservative
six-sigma plus two-channel margin. We used the actual finite-window
response throughout. Every physical and residual pair met the margin.
Physical first moments agreed with the earlier full moments to
better than 7e-11 km/s. The 32 MiB array is on Grammar in
`/gpfs/kjhan/RAR_QUMOND/analysis/rar_p2_bank_1796357/bank.npz`.
The archive includes its checksum and generation code. The smaller
local manifest covers the files stored in Git.

The primary set uses one target per group. We omit J103523 rather
than J104016 as in the earlier bound. We also replace J104016 with
J103523, restrict the sample to the two centrals, drop the pilot,
drop J124350 and use the four fields with full support under both
stellar priors as separate sensitivity checks.

[Grammar 1796384](results/rar_p2_recover_1796384/joint.csv)
compares libraries and injections from the same experiment in each
row. It checks the fast likelihood against an explicit mixture of
signed templates, reversal of the signs and labels, and identical
libraries. [Grammar 1796396](results/rar_p2_recoveryfig_1796396/paired.csv)
independently sums the six likelihood ratios for each mock survey.
With Hanning correlations and the same stellar prior in the library
and injections, the balanced recovery fractions are as follows.
Each entry gives constant SFR then formed mass, in per cent.

| Contrast | First moment | With line shape | With line shape, omit first annulus |
|---|---:|---:|---:|
| Physical | 72.12 / 73.29 | 100 / 100 | 100 / 100 |
| Smooth only | 71.63 / 73.19 | 100 / 100 | 100 / 100 |
| Residual only | 53.52 / 52.93 | 95.80 / 93.41 | 81.10 / 80.52 |

![Blind recovery under correlated noise](results/rar_p2_recoveryfig_1796396/recovery.png)

The [figure](results/rar_p2_recoveryfig_1796396/recovery.pdf) labels
the injection prior by colour. Bars are 1.96 paired Monte Carlo
standard errors. Zero observed errors in 1024 pairs give zero sample
variance, with no guarantee of perfect future recovery. The smooth
control alone reproduces the high accuracy. The physical comparison
keeps the overall normalization, whereas the earlier conditional
bound projects smooth terms out of the measurements. The residual
control changes the entire underlying velocity field before applying
the nonlinear response and uses a library specific to that control.
Its accuracy cannot be interpreted as recovery of residuals from
the physical experiment.

## A confident relative choice can mask a poor fit

[Grammar 1796402](results/rar_p2_stress_1796402/stress.csv) always
uses the physical templates. It reproduced every nominal six-field
log likelihood ratio from 1796384 field by field with a second
implementation. It keeps the norm of the observation in each
likelihood. For each gravity model, the first 512 injections from
that model calibrate the lower 5% tail of the joint log predictive
density. We assess the remaining 512 per label. The empirical
cut has finite calibration error. At nominal noise, both models
fall below their cuts in 6.45–7.62% of the physical injections.

| Injected data | Balanced accuracy for the gravity label | Both fits fail |
|---|---:|---:|
| Physical | 100% | 6.45–7.62% |
| Smooth difference only | 100% | 8.50–10.25% |
| Residual difference only | 60.74–68.26% | 38.38–53.91% |
| Projected brightness tilt | 100% | 64.55–65.04% |
| Twice the assumed noise | 99.02–99.71% | 100% |

The tilt multiplies the projected signal by 0.9 at the first
annulus and 1.1 at the last, interpolating between them. It does
not change the baryonic potential or the noise. This deliberately
coherent stress test does not estimate the actual brightness error.
When the fit knows that the rms has increased by a factor of two,
four or eight, the corresponding accuracies are 99.61–99.90%,
92.19–95.70% and 75.10–78.91%.

For residual-only injections the physical classifier gives odds
above 19 to 1 for the wrong label in 23.54–30.37% of cases. In
12.79–13.28% of all cases it does so even when the check does not
reject both fits. The smooth control therefore needs a direct test.
The relative preference between two rigid physical templates cannot
by itself establish the presence of small-scale structure.

## Do the spectra require more than a smooth contrast?

[Grammar 1796407](results/rar_p2_increment_1796407/rates.csv)
compares full and smooth libraries on the same observations. The score
is the log predictive density under the full library minus its value
under the smooth one. Each density averages over QUMOND and NFW with
equal probabilities after multiplying the field likelihoods for each
gravity law. The smooth case keeps the geometric mean curve of each
pair and the quadratic part of its log speed ratio. Features common
to both curves can therefore survive in the control. We test the
remaining *contrast*, not the existence of structure in either curve.

For each stellar assumption and feature set we calibrate a threshold
on the first 512 smooth injections per label. We take the larger of
the two order statistics at rank ceil(0.95 × 513). The last 512
per label measure the detection and false-positive rates. The same
nominal line threshold applies to the tilt stress test. The table
shows rates in per cent for constant SFR then formed mass.

| Six-field measurement | Detection | False positive |
|---|---:|---:|
| First moment | 4.88 / 4.39 | 4.30 / 3.81 |
| Add line shape | 52.93 / 43.07 | 5.27 / 4.49 |
| Add line shape, omit first annulus | 21.00 / 19.53 | 5.08 / 5.37 |
| Add line shape, coherent brightness tilt | 53.03 / 49.61 | 29.88 / 31.54 |

For the tilted smooth injections the false-positive rates for
QUMOND alone reach 59.77% and 63.09%. Neither NFW series gives
a false positive. Averaging across gravity laws masks this asymmetry.
Omitting J124433 from the nominal spectral test gives detection rates
of 42.09% and 41.21%. The two centrals alone give 32.91% and 25.00%.
These are tests on synthetic data with fixed geometry. There is no
observational claim of excess structure.

## Marginalizing the radial brightness gradient

[Grammar 1796425](results/rar_p2_tilt_1796425/rates.csv) repeats
the physical versus smooth test with new noise and rotation signs.
The template and injection draws are unchanged. We use a common
gradient across spectral weights of a given annulus in one galaxy.
The fractional brightness change runs from −α in the first annulus
to +α in the last. The fitted distribution of α is Gaussian with
mean zero and standard deviation 0.1, independently for each galaxy.
This is an assumed sensitivity scale. No observational calibration
sets it. The tests use no gradient, α = +0.1 or −0.1 in every field,
or independent random gradients drawn from the fitted distribution.

For each template let w be the whitened change in prediction for
α = 0.1. Marginalization adds wwᵀ to the unit noise covariance.
The log likelihood includes both the inverse correction and the
log determinant ln(1 + wᵀw). The code checks the rank-one result
against direct matrix solves for both signs. We compute upper-tail
cuts separately under zero and random gradients, using the same
split as before. Each test reuses its noise draws across methods.

The fixed model below uses zero-gradient calibration. The model
that integrates α uses calibration under random gradients. Within
each cell the first percentage uses the constant-SFR assumption
and the second uses formed mass. The percentages average the two
gravity labels with equal weights.

| Injection | Fixed false positive | Integrated false positive | Integrated detection |
|---|---:|---:|---:|
| Zero | 4.49 / 4.39 | 5.18 / 3.71 | 50.78 / 38.28 |
| +0.1 | 28.13 / 30.08 | 5.37 / 4.10 | 47.85 / 35.84 |
| −0.1 | 20.21 / 17.48 | 5.08 / 3.81 | 54.10 / 42.58 |
| Random | 9.57 / 10.06 | 5.27 / 3.81 | 51.27 / 39.06 |

With fixed brightness, positive gradients cause false detections
in 56.25 / 60.16% of smooth QUMOND injections and none of the
smooth NFW injections. Negative gradients reverse the affected
label, with 40.43 / 34.96% for NFW and none for QUMOND. Integrating
the gradient reduces this effect. The highest rate for a single
label in the primary sample is still 8.01% (QUMOND, +0.1, constant
SFR). Using zero-gradient calibration for the integrated likelihood
also reduces the mean false-positive rates at +0.1 to 4.88 / 4.39%
and at −0.1 to 4.59 / 3.91%. The change cannot be ascribed solely
to switching the calibration sample.

For random gradients with matched calibration the detection rates
fall to 43.65 / 32.23% without the pilot, and to 30.18 / 23.44%
for the two centrals alone. Transforming the projected signal by
a single linear gradient tests only one error mode. Geometry,
pressure, masks, real noise covariance, tides, and the response
of the halo to baryons remain uncertain. The NFW comparison is
conditional on the stellar prescription and unstripped haloes.
Independent hydrodynamic predictions and tests of emission profiles
are needed before using an observed likelihood ratio to argue for
a gravity law. No target velocity maps or spectra entered these tests.

![Gradient sensitivity under correlated noise](results/rar_p2_tiltfig_1796442/gradient.png)

[Grammar 1796442](results/rar_p2_tiltfig_1796442/gradient.pdf)
recomputed the thresholds and rates from the stored likelihood
differences. The dashed line marks the nominal 5% false-positive
rate. SFR denotes the constant-SFR prescription and mass denotes
the formed-mass prescription.

## Measured H I intensity and the response of the velocity dipoles

[Grammar 1796469](results/rar_p2_gain_1796469/sites.csv) uses
the integrated intensity and channel counts for the same seven
WALLABY targets. The velocity maps and spectra remain blinded.
We keep the field solution, beam, geometry, mask, extraction weights
and noise covariance unchanged. At each selected image pixel we
multiply the simulated spectrum after convolution by the ratio of
the measured integrated intensity to its prediction. We apply the
catalogue flux correction to the measured image, as in the original
radial fit. The shape of the line at a given pixel stays fixed.
This is a test of the projected intensity response. It does not
change the gas mass distribution or recompute the gravitational or
pressure terms.

Write W for the original weights, B for beam convolution and pixel
averaging, I for the intrinsic brightness and u for the line-of-sight
projection of a unit circular speed. The ring gain is the ratio
of W times the modified B(Iu) to W times B(Iu). We use a constant
speed as a probe for this ratio. The denominator includes the
original beam response. We verified the adjoint by direct
convolution of a constant, u, radius times u and a sinusoidal
test field. The original weights cancel a spatially uniform
systemic velocity for the original brightness. After changing
the brightness, a residual monopole contributes to the dipole.
For J130235 the largest absolute coefficient is 0.458. A uniform
5 km/s offset alone can contribute 2.29 km/s to that dipole.

![Radial response for the seven targets](results/rar_p2_gplot_1796481/gain.png)

The [figure](results/rar_p2_gplot_1796481/gain.pdf) shows the
[25 measured responses](results/rar_p2_gain_1796469/response.csv)
and straight lines fitted over radius. J104016 and J130235 depart
from their lines by up to 0.199 and 0.193 in gain. The outermost
gain in J130235 reaches 1.444. Only this galaxy contains negative
pixels in the tested support. [Grammar 1796481](results/rar_p2_gplot_1796481/negative.csv)
checked all 24 negative values among 2132 pixels. Using signed
intensity in place of the nonnegative values in the simulation
reduces the outer gain to 1.435. In each of the six annuli the
removed negative flux is below 0.46% of the positive flux.
This check applies to the unit probe.

The deviations include intrinsic asymmetry, fit residuals, noise
and mask selection. They provide neither a measurement of a random
calibration uncertainty nor independent measurements of the underlying
rotation curve. The axisymmetric prediction was fitted to these same
images. We use the image as an alternative weighting of the local
line profiles to assess sensitivity.

[Grammar 1796478](results/rar_p2_screen_1796478/checks.csv) first
reproduced the archived first moments and all six odd spectral
projections exactly for the physical and smooth libraries. We then
used the modified adjoint for both, holding every latent draw fixed.
For example, under constant SFR, the median noise-weighted change
for J104016 is 7.09 for QUMOND and 7.35 for NFW. Scaling each annulus
by the measured unit-speed response reduces these discrepancies to
0.76 and 0.75. For J124350 the corresponding residuals are 1.58
and 1.55. A scalar response cannot reproduce an arbitrary change
in angular weighting within a ring.

## Sensitivity to the assumed brightness distribution

[Grammar 1796509](results/rar_p2_maptest_1796509/rates.csv) compares
five likelihoods with new rotation signs and noise realizations.
The same disjoint split supplies 1024 templates per model, 512
calibration surveys and 512 test surveys per gravity label. The
primary six targets have different group identifiers. We evaluate
each fit on the original angular weights, the image-based weights
and their midpoint. Calibration uses the corresponding assumption
of the fit. It is separate from the test injections.

The gradient model uses the earlier 0.1 standard deviation. The ring
model scales every spectral weight by the unit-speed response. The
map model uses the full pixel-by-pixel change. The last model adds
a Gaussian nuisance term along the difference between the two
projected signals, independently for each galaxy. Its centre is the
midpoint and its standard deviation is half the difference. This
is a linear model in observable space. It permits extrapolation and
does not impose a positivity constraint on a physical brightness map.

The table gives percentages for image-weighted injections under the
constant-SFR and formed-mass assumptions, respectively. The first
column of rates measures rejection of both gravity labels in physical
injections. The other two measure false positives under the smooth
contrast and detections of the full contrast. The tests use separately
calibrated 5% tails and no preselection on absolute fit.

| Fit | Both rejected | False positives | Detections |
|---|---:|---:|---:|
| Axisymmetric | 100 / 100 | 9.38 / 5.86 | 50.00 / 39.26 |
| Gradient | 99.71 / 99.71 | 6.35 / 6.45 | 45.70 / 39.75 |
| Ring | 13.38 / 14.55 | 4.69 / 5.18 | 49.51 / 44.04 |
| Map | 6.25 / 5.37 | 3.03 / 3.42 | 43.07 / 36.91 |
| Gaussian nuisance | 7.52 / 7.32 | 4.30 / 4.00 | 49.51 / 37.89 |

All five classifiers identify every gravity label in these particular
physical injections. The absolute fits show why this is insufficient.
For midpoint injections even the full map model rejects both gravity
labels in 37.79 / 39.36% of cases. The Gaussian nuisance model gives
3.22 / 3.13%. Omitting J130235 from the image-weighted test leaves
the latter model with a false-positive rate of 4.79 / 4.59% and a
detection rate of 45.51 / 40.04%. The two centrals alone give 28.61 /
25.00% detection. Omitting the pilot gives 40.43 / 37.89%.

These tests deliberately span one measured direction in the space
of spectra. Successful interpolation along this direction is not a
validation on independent sky structure. The mask and brightness
can also correlate with the noise in the unseen channels. This
experiment does not simulate that correlation. It establishes a
failure of a simple radial gradient for these map-weighted injections,
without testing whether the observed spectra prefer either gravity law.

The larger arrays are in the corresponding job directories below
`/gpfs/kjhan/RAR_QUMOND/analysis/`. The Git archives for 1796469,
1796478 and 1796509 include the full checksum manifests and a
separate local manifest for the smaller files.
