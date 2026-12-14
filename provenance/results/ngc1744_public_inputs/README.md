# NGC 1744 source products from MHONGOOSE and S⁴G

We retrieved the two primary-beam-corrected H I moment-zero maps and the companion projected masks and primary beams for J0459-26. The six files are in `/home/kjhan/BackUP/rar/data/mhongoose/ngc1744`. Their byte counts agree with the release and Astropy FITS verification passed. The stellar source file is the S⁴G fixed-ellipse 3.6 micron profile noted in the [catalogue screen](../rar_feature_sample_20261203/README.md). The [input manifest](inputs.sha256) covers all seven inputs. No velocity field or cube was downloaded in the source-data check. [MHONGOOSE Deep Data Release 2](https://drive.google.com/drive/folders/1fK_N3-CgGhL1HKbdgivMy01wQHiIWTx_) · [S⁴G P3 profile](https://irsa.ipac.caltech.edu/data/SPITZER/S4G/galaxies/NGC1744/P3/)

The FITS moment-zero headers use Jy beam⁻¹ m s⁻¹. We propagated the Gaussian restoring-beam ellipse to disc coordinates at an inclination of 62°, position angle of 162° east of north, and distance of 9.3 Mpc. [Published orientation](https://arxiv.org/html/2606.18104#S3) · [Published distance](https://arxiv.org/html/2404.01774#S2.T1)

| Weighting | Map dimensions | Sky beam (arcsec) | Beam PA | Disc-plane beam (kpc) |
| --- | ---: | ---: | ---: | ---: |
| r00_t00 | 2700 × 2700 | 8.03 × 7.16 | 145.35° | 0.695 × 0.358 |
| r10_t00 | 1080 × 1080 | 26.54 × 19.13 | 134.62° | 2.040 × 1.078 |

The finer map resolves smaller structures, while the coarser map supplies a check on flux and large-scale structure. The projected masks remain to be compared with the intensity footprints, including annular coverage and flux at each resolution. The beam ellipses measure geometric resolution. A usable kinematic radial range must also account for noise, projection, and correlations in a fit to the cube. The data check does not select a primary triplet.

## Staged annular coverage measurement

The [Grammar job](../../tools/ngc1744_hi_profiles.sbatch) verifies the input hashes, then checks that the three sky grids agree within each weighting. The [profile program](../../tools/eso444_mhongoose_hi.py) compares the projected mask with the detected intensity footprint and measures signed H I mass and the source-mask area fraction in 16-arcsec annuli from 0 to 640 arcsec. The 16-arcsec interval samples the finer map at about one deprojected major-axis beam width and oversamples the coarser map. Adjacent annuli can be correlated. The 640-arcsec edge is a measurement limit. The program reports the total detected mass from the full map as well as the mass enclosed within the profile edge, so any detected flux outside the profile can be checked. The run uses a fixed centre and orientation from the deep profile analysis. The job requests one CPU, 2 GiB, and five minutes on Grammar and writes compact CSV and JSON products without snapshots.

## Two-dimensional stellar light

The S⁴G archive supplies the original 3.6 micron mosaic, the ICA old-stellar light image, and the ICA mask for the same Spitzer observation (AOR 22528768). We retrieved all three and verified their FITS headers. The ICA and mask arrays share a 956 × 770 TAN grid at 0.75 arcsec per pixel. The original mosaic covers a larger area on a 1721 × 1386 grid. The original and ICA images have different reference coordinates and pixel origins, so a comparison requires sky-coordinate registration and a common aperture. The mask has the same sky grid as the ICA product. The images are archived by checksum in [stellar_images.sha256](stellar_images.sha256). [S⁴G data access](https://irsa.ipac.caltech.edu/data/SPITZER/S4G/galaxies/NGC1744.html)

S⁴G classifies NGC 1744 as a barred spiral, SB(s)d. The ICA stellar light retains the two-dimensional structure and enables a comparison of the predicted radial and tangential forces with an azimuthally averaged stellar model. Using all sectors in a published H I surface-density profile does not establish circular flow near the stellar bar. The stellar light still requires a mass-to-light ratio, a vertical profile, and checks on the ICA footprint and total flux before constructing a gravity source. [S⁴G morphology atlas](https://www.oulu.fi/astronomy/S4G_STRUCTURES/atlas_4.html)

## Independent bar-size estimates

The bar radius for NGC 1744 is 1.07 kpc in the TYPHOON analysis, based on near-infrared isophotes and the geometry and distance adopted by that study. Rescaling only the distance from 9.9 to 9.3 Mpc gives 1.01 kpc. The Carnegie-Irvine Galaxy Survey lists an intrinsic bar radius of 53.81 ± 3.00 arcsec, or 2.43 ± 0.14 kpc at 9.3 Mpc. The CGS table already deprojects the angular radius. The two photometric definitions and viewing geometries remain distinct after rescaling the distance. [TYPHOON, Table 1 and Appendix B](https://arxiv.org/pdf/2212.10751) · [CGS bar radius, Table 4 and column notes](https://cgs.obs.carnegiescience.edu/CGS/publication_material/CGS2_table4.pdf)

The estimates provide two scales for an inner-radius sensitivity check after the H I coverage is known. For example, using the larger central bar estimate and leaving one fine-map major-axis beam width beyond the bar gives an inner edge near 3.12 kpc. A triplet beginning there would require reliable coverage to about 5.90 kpc if both spacings were two fine-map beam widths. These geometric estimates do not specify the radial extent of streaming motions. No triplet is registered and no velocity data were opened.

The two projected masks label multiple objects. Label 1 is centred within 0.71 arcmin of the adopted centre in both maps. Label 2 lies about 32.75 arcmin away and has 210 and 173 nonzero moment-zero pixels in the fine and coarse maps. Labels farther out have no finite primary-beam-corrected intensities. We verified that the nonzero finite pixels agree with the finite portions of the labelled footprints. The prepared job retains label 1 only (73,411 fine and 15,091 coarse pixels). The original binary-mask checks for ESO 444-G084 still pass on the actual inputs. [Deep Data Release 2 instructions](https://drive.google.com/file/d/1O34h8T16OsyUq-Q-xQ9GbO3HkU41GnEK/view)

## Stellar input choice and aperture normalization

The S⁴G P5 summary gives NGC 1744 an ICA quality flag of 3, the lowest visual quality category. The nominal stellar fraction of 0.684 applies to the 199.5-arcsec ICA analysis aperture. We will use the original 3.6 micron mosaic and mask as the starting photometric input, with the ICA decomposition reserved for sensitivity checks. The P2 foreground mask shares the P1 image shape (1721 × 1386), reference coordinates, reference pixel, and linear WCS. Both specify the same Spitzer observation. [P5 quality table](https://irsa.ipac.caltech.edu/data/SPITZER/S4G/docs/P5_table.txt) · [Mask documentation](https://irsa.ipac.caltech.edu/data/SPITZER/S4G/docs/pipelines_readme.html)

The aperture-corrected fixed-ellipse P3 curve of growth gives the enclosed light below, interpolating in flux. The ellipses follow the P3 photometric geometry. At 9.3 Mpc the tabulated angular semimajor axes corresponding to 3.12 and 5.90 kpc are 69.2 and 130.9 arcsec. The ratio of local isophotal intensity to the P3 sky term exceeds 16 at both apertures. A sky subtraction and common-aperture flux comparison for the 2D mosaic remain to be done before preparing a mass map. [P3 photometry](https://irsa.ipac.caltech.edu/data/SPITZER/S4G/galaxies/NGC1744/P3/) · [Verified image hashes](stellar_images.sha256)

| P3 semimajor axis (arcsec) | Cumulative 3.6 micron flux (mJy) | Isophotal intensity / P3 sky term |
| --- | ---: | ---: |
| 69.2 | 30.08 | 41.9 |
| 130.9 | 54.89 | 16.0 |
| 199.5 | 66.90 | 3.83 |
| 216.0 | 68.22 | 3.06 |
| 342.0 | 71.25 | 0.58 |

## Staged original-image flux comparison

The IRSA S⁴G catalogue lists an IRAC1 sky level of 0.041357 MJy sr⁻¹ and a large-scale sky RMS of 0.003299 MJy sr⁻¹ for NGC 1744. The centre from the one-based P3 image coordinates agrees with the catalogue position after transformation through the linear P1 WCS. The [Grammar job](../../tools/ngc1744_stellar_photometry.sbatch) uses the fixed P3 ellipses at 69.2, 130.9, 199.5, and 216.0 arcsec. It subtracts the catalogue sky from the P1 mosaic, restores the area of masked or missing pixels with the mean of the valid pixels in each 2-arcsec shell, and propagates the large-scale sky term coherently over each aperture. It compares the integrated flux with the *uncorrected* P3 aperture magnitude and also reports the aperture-corrected P3 value. The mask restoration is used for this normalization diagnostic. The 2D force source will require a separate treatment of missing azimuthal structure. The job requests one CPU, 2 GiB, and five minutes. It writes small tables without snapshots or velocity inputs. [S⁴G catalogue](https://doi.org/10.26131/IRSA335) · [Photometry input checksums](photometry.sha256)

The original image and foreground mask leave usable pixels in every 2-arcsec shell in the staged apertures. The masked or missing fractions are 0.52%, 1.95%, 6.38%, and 7.63% at the four increasing semimajor axes. The S⁴G photometric centre is offset by 11.95 arcsec (0.54 kpc projected) from the adopted H I kinematic centre. Projecting the same offset into the fixed H I disc geometry gives 0.17 kpc along the major axis and 1.09 kpc along the minor axis. The values compare two adopted centres and do not establish a physical displacement. For a fair bar test, the 2D and circularized stellar maps should use the same stellar centre and the same placement relative to the gas. Centring both components together is a separate sensitivity case. The preflight used pixel availability and catalogue positions without measuring new aperture fluxes. [S⁴G catalogue](https://doi.org/10.26131/IRSA335) · [H I geometry](https://arxiv.org/html/2606.18104#S3)

## Paired centre diagnostic before velocity analysis

The photometry runner also stages a point-symmetry comparison of the original 3.6 micron mosaic around the P3 and adopted H I centres. Use the H I inclination and position angle for both centres. The 13 annuli from 0 to 208 arcsec match the first 13 H I bins. They sample stellar light and do not define a kinematic triplet.

At each image-plane offset, sample the two opposite positions around each centre by bilinear interpolation. Use an offset only when all four samples have valid interpolation support. The common fraction counts the retained offset pairs relative to the full offset grid in the annulus. The statistic divides the sum of absolute differences between opposite intensities by their total sky-subtracted light. A nonpositive denominator gives no value. Report the coherent sky shifts of plus and minus one large-scale sky RMS separately. The unnormalized differences do not depend on a constant sky. Pixel pairs share interpolation weights and the image point spread function, so their count cannot supply an independent-sample error.

An exactly point-symmetric bar contributes no odd residual about its centre. Intrinsic asymmetry, residual foreground sources and noise can change the result. Preserve both centres for the force sensitivity analysis and avoid selecting a centre by agreement with either gravity model. The [synthetic tests](../../tools/test_ngc1744_stellar_photometry.py) cover a displaced centre, shared mask, missing pixels and nonpositive flux.

## Matched stellar light maps for force comparisons

The [photometry runner](../../tools/ngc1744_stellar_photometry.sbatch) stages two sets of signed flux samples within 208 arcsec, one about each centre. The [map builder](../../tools/ngc1744_light_maps.py) retains the native pixels in disc coordinates, with projected pixel solid angle used to convert sky-subtracted brightness to mJy. Each archive records the major and minor coordinates in arcsec relative to its own origin and a Boolean mask of measured samples. Use the two pixel origins and the east/north matrix in geometry.json to place the P3 origin relative to the H I centre before comparing forces. Keep that placement identical for both members of a pair.

Within each 4-arcsec shell, fit a constant, a linear radial term and sine and cosine terms of orders one and two to the valid pixels. Predict missing samples only. A separate fill uses the observed shell mean. Each restored map has a circular control with the same total flux per shell, distributed uniformly over the native pixel centres in that shell. This controls the radial profile at the shell width. The difference includes all angular structure and sub-shell radial variation. It does not isolate a bar uniquely. The CSV tables report fit conditioning, measured area in pixels, signed flux, negative contributions and the response to a coherent sky offset.

These are intermediate light products. Conversion to a gravitational source requires checking the photometric normalization, negative flux, truncation beyond 208 arcsec, mask sensitivity, mass-to-light ratio and vertical structure. The runner neither clips negative flux nor reads rotation speeds.

## Registering atomic hydrogen and stellar light

The [disc preparation job](../../tools/ngc1744_disc.sbatch) keeps the detected pixels of label 1 separately for each moment-zero map. The [coordinate transform](../../tools/ngc1744_disc.py) takes east and north offsets from the adopted H I centre into major and deprojected minor angular coordinates. For the stellar mosaic we approximate local offsets with the linear WCS. Add the two entries of `origin_in_hi_disc_arcsec` to each stellar map's major and minor coordinates exactly once for placement in the gas frame. In a comparison that intentionally aligns the two centres omit this shift. Keep the placement fixed between a restored map and its circular control.

The gas products retain signed H I masses. For a nonnegative alternative, set negative pixels to zero and multiply the surviving pixels in each 16-arcsec annulus by the ratio of signed mass to positive mass. An empty annulus stays empty. Reject negative annular totals and samples outside the 640-arcsec edge. Check counts and masses against [job 1737671](../ngc1744_hi_1737671/measured/annuli.csv) in all 40 annuli for each resolution. The correction preserves annular totals but changes angular structure, so its force effect still needs measurement. The maps exclude helium, molecular gas and undetected H I. The job reads no rotation velocities.

## Packing the paired surface densities

The [packing job](../../tools/ngc1744_source.sbatch) takes a full revision, completed light and H I job IDs, and explicit choices such as `--centre P3 --fill harmonic --config r00_t00 --ml 0.5`. The [source builder](../../tools/ngc1744_source.py) uses the P3 corrected aperture flux divided by the area-restored mosaic flux at 199.5 arcsec by default. This is a single global normalization. Vary the aperture to test sensitivity. As for DDO 52 we use a 280.9 Jy zero point, solar absolute magnitude 3.24 in the same convention and a gas factor of 1.33 for helium. The mass-to-light ratio applies to the corrected original mosaic. No ICA fraction is applied.

The stellar model stops at 208 arcsec. Negative samples are removed with signed flux conserved per 4-arcsec shell, rejecting a negative shell. The circular control preserves those same shell sums. Both models use identical H I samples and the same stellar origin. The 64 kpc square covers the full 640-arcsec gas aperture at 9.3 Mpc. Cloud-in-cell deposition at 125 pc pitch checks total mass and both first moments. This pitch describes the source grid only.

Each compressed file expands to a two-column disc_map_code.dat for gravity type −6 with boxlen 1. Use one identical decompressed file for the QUMOND and Newtonian baryon fields of each morphology. Add the independently specified halo to the Newtonian branch for the fixed-source comparison. The packed files contain neither a halo nor a vertical profile. Check outer stellar truncation, sky and aperture effects, disc thickness, box boundaries and force convergence before selecting comparison radii. No observed velocities enter packing.

## Morphology response of the periodic reference fields

The [Grammar reference job](../../tools/ngc1744_forces.sbatch) takes the revision, packing job ID and explicit `--star-height` and `--gas-height` in kpc, `--mesh` and `--box-scale`. Compare 256 cells in 64 kpc with 512 in 128 kpc for a boundary test at fixed 250 pc spacing. Compare 256 and 512 in 64 kpc for a mesh test. The [solver interface](../../tools/ngc1744_forces.py) reuses the two periodic Poisson solves and exponential vertical integrals from the DDO 52 reference. It does not test the compiled lagRamses solver or AMR interfaces. No snapshots are written.

For each stellar morphology, store inward and positive azimuthal acceleration in m s⁻² at 64 equally spaced angles per ring, beginning on the positive major axis. The 13 radii are the centres of the stellar diagnostics. They do not select a primary triplet. Save the raw fields and a sensitivity case subtracting the acceleration at the H I origin. This subtraction assumes a freely accelerating origin. It does not determine the actual orbital motion of the centre. Apply the local vector law before subtracting the centre value.

The same spherical NFW halo is added to both Newtonian baryon fields using the nominal photometric relation and the truncated stellar mass. This is a fixed-source control. The halo cancels in the resolved minus circular difference in linear acceleration. The excess over NFW therefore isolates the change in QUMOND response relative to the baryon field for this geometry. The excess over the local vector prescription tests whether the pointwise response accounts for the effect. Neither comparison eliminates a live halo response or noncircular gas flows. Retain the signed sine and cosine coefficients at orders one and two to preserve phase. Tangential acceleration is not an observed rotation speed.

## Compiled uniform-grid validation

The [compiled job](../../tools/ngc1744_fixed_field.sbatch) accepts a full revision, a completed source job ID and the same two explicit exponential heights in kpc as the reference. The existing disc-map executable from build 1602168 runs four static cases on a 256 cubed grid in 64 kpc. Each morphology shares an identical input map between the Newtonian and QUMOND runs. The static gas is a numerical background. No particles, feedback, cooling or star formation evolve. There is no external field. The CPU FFTW solve uses a periodic box without refinement.

Each case requests one step-one dump through foutput=1, with nstepmax=1, noutput=1, aout=1.1, tout=1.0d100 and fbackup=1000000000. The scale factor stays at one. The archived DDO 52 natural QUMOND HDF5 file measured 3,585,642,400 bytes. Expect about 13.4 GiB for four such files and budget 24 GiB in total. The runner checks free space, records absolute effective namelist paths before launch and rejects extra output directories and backups.

The [analysis](../../tools/ngc1744_fixed_field.py) compares the full three-component acceleration against the discrete reference and checks the periodic Laplacian of the Newtonian potential and the QUMOND minus Newtonian potential against the baryonic and phantom sources. Each relative force norm and each source residual statistic must be at most 1e-6. The report separately records peak absolute differences in inward and tangential acceleration and at the origin. The harmonics and halo comparisons use the compiled force samples. Agreement on the same grid tests numerical implementation only. Boundary effects, mesh convergence, AMR errors and the observational interpretation remain separate questions.

## RAR curvature before opening the velocities

Both field runners write rar.csv. The [curvature program](../../tools/ngc1744_rar.py) samples every triplet with 32 arcsec spacing in the 13-ring grid. At each radius it takes the median inward acceleration over a full ring or within 30 degrees of either major axis. It evaluates the empirical RAR at the Newtonian radial median. The local vector prescription instead acts on each vector before taking the median. A nonpositive median invalidates the corresponding logarithmic statistic.

For each model subtract the line joining the two endpoints in log radius and log acceleration from the central log acceleration. The QUMOND minus empirical curvature is the same operation on the log RAR residual. The QUMOND minus NFW curvature also equals the difference of their residual curvatures wherever both use the same valid empirical baseline. The table includes all three baryonic accelerations. Matching galaxies or sectors at similar accelerations requires additional conditioning. The nine overlapping triplets, three sectors, two centre treatments and two morphologies are correlated diagnostics of one galaxy. None defines a primary detection.

On an allocated Grammar CPU pass three completed reference directories in order (256 cells in 64 kpc, 512 in 64 kpc, 512 in 128 kpc), followed by a new output CSV path. Require identical source digest, scale heights, halo parameters and revision. The mesh and box shifts each subtract the first result. Report sign stability and the larger absolute shift divided by the absolute baseline gap. A zero baseline gives no ratio. Two comparisons cannot bound the continuum or isolated-boundary error. The [synthetic tests](../../tools/test_ngc1744_rar.py) inject a 0.05 dex excursion and a sign reversal in mock fields for regression checks only.

## Opposite-side acceleration contrast

The [linear contrast](../../tools/ngc1744_odd.py) complements the logarithmic RAR analysis. The two main-axis sectors of the [DDO 52 pilot](../ddo52_vector_1746290/curvature.csv) exhibited opposite signs of the field minus local vector curvature. Those measurements used log accelerations and sector medians. They motivate a separate force test for NGC 1744.

At each radius subtract the mean inward force in the negative major-axis sector from the positive one. Each sector contains the central direction and five samples on each side, equally weighted on the 64-angle grid. For each triplet subtract the linear interpolation of these endpoint differences in log radius from the middle difference. Keep acceleration in m s⁻² throughout. A centred spherical halo adds the same radial term on both sides at a given radius, so it drops out before interpolation. A spatially uniform Cartesian acceleration adds a radius-independent term to the sector difference. The interpolation weights sum to zero after subtraction, removing that term even if it differs between the two models. Neither cancellation generally holds after taking logs.

The odd.csv table records the signed contrast for each field, QUMOND minus each control and the maximum absolute log mismatch of the two Newtonian sector means over all three radii. Nonpositive means leave that mismatch undefined. A small mismatch in radial means does not establish identical local acceleration vectors. The two internal consistency checks compare the NFW result with the Newtonian baryon result and each raw contrast with its origin-subtracted version. The [synthetic regression](../../tools/test_ngc1744_odd.py) uses an injected one-sided change of −3 × 10⁻¹² m s⁻² and deliberate violations of both cancellations.

A nonzero excess could also reflect a displaced or asymmetric halo, a different baryon map, or biases in recovering the acceleration from streaming velocities. This is a model-space diagnostic. Comparing it to data requires an H I forward model that treats pressure, noncircular motion, angular selection and resolution. The fixed sectors and overlapping triplets do not supply independent trials.

## Systemic velocity sensitivity and Astra review

Astra recommended testing the velocity zero point before interpreting the opposite-sector force contrast. For a diagnostic only, let the positive major axis recede and assign each inward acceleration g a pressureless speed V = sqrt(R g). Let p = sin(i) cos(theta) on the positive side, with inclination 62 degrees. At matched angles on opposite sides, an adopted minus true systemic offset d changes the deprojected speeds to V+ − d/p and V− + d/p. The change in their squared-speed difference divided by radius is −2 d (V+ + V−)/(p R). The quadratic terms cancel for this symmetric sampling. The linear term generally survives interpolation in log radius.

For each triplet odd.csv gives the resulting acceleration derivative per km/s and the signed systemic offset that would reproduce the QUMOND minus control gap for each control. A slope of magnitude at most 1e−25 m s⁻² per km/s is treated as unresolved. These offsets are sensitivity scales, not fitted offsets. The separate LOS sum column uses the radial contrast of the paired mean of p (V+ − V−) in km/s. Subtracting a common systemic velocity shifts each ring sum by the same amount and cancels in this contrast. Reversing the adopted receding side reverses its sign. An outward or zero force in any required sample leaves the corresponding velocity diagnostics undefined. Tests compare direct line-of-sight projection at three imposed offsets with the analytic response.

The force proxy omits pressure, streaming, intensity weights and the telescope response. Astra recommends a symmetric rotating disc with the measured H I brightness and mask, convolved with the beam, varying the centre, velocity zero point, inclination and noncircular flows before opening the observed velocities. A displaced centre can introduce a residual even for a spherical halo. If plausible nuisance settings reproduce the model gap or reverse its sign, do not promote the statistic to a primary discriminator.

## Differential beam test with prescribed symmetric rotation

The [beam experiment](../../tools/ngc1744_beam_null.py) holds the velocity centre at the H I origin. It assigns a symmetric rotation speed Vflat R / sqrt(R² + Rt²) to the nonnegative fine-map samples of target label 1. The [Grammar job](../../tools/ngc1744_beam_null.sbatch) takes the revision, light and gas job IDs, then explicit arguments such as `--vflat 100 --turn 64` in km/s and arcsec. These are test inputs, independent of the observed rotation curve.

Transform both restoring-beam covariance matrices into disc coordinates. Smooth with their coarse minus fine covariance, rejecting a nonpositive eigenvalue. Within five Gaussian standard deviations evaluate the ratio of the smoothed intensity times projected speed to the smoothed intensity. The same calculation on the superposition of the original and half-turned brightness distributions tests sensitivity to asymmetry in the light and its mask. The normalization cancels in the ratio. With matched centres the symmetric control should have zero opposite-side sum at the true systemic velocity.

Evaluate all eleven sightline pairs at each radius around the H I and P3 positions. Report the acceleration difference contrast and velocity sum contrast at adopted minus true systemic offsets of 0 and ±1 km/s. A missing denominator invalidates every triplet involving that sightline. A positive denominator alone does not establish a measurable velocity. The [tests](../../tools/test_ngc1744_beam_null.py) include a one-sided light enhancement, an offset sampling centre and incomplete sectors.

This estimates the incremental effect of degrading a fine-resolution brightness template. Multiplying the fine moment-zero map by an imposed velocity cannot reconstruct an observed fine moment-one numerator. The coarse map supplies its beam parameters only. The experiment does not model the coarse detection mask, intrinsic fine-beam mixing, finite channels, noise or pressure support. A small residual here cannot establish that an observed asymmetry is gravitational.

## Paired differential beam transfer

The [transfer runner](../../tools/ngc1744_beam_transfer.sbatch) takes the revision, disc ID, packed source ID, force job ID and either `reference` or `compiled`. Both force runners store the two Cartesian midplane components in SI units for both morphologies. The [transfer calculation](../../tools/ngc1744_beam_transfer.py) uses the same fine H I pixels for gravitational input and brightness weights, checked by digest. It samples the full midplane at native tracer positions, including gas beyond the last diagnostic ring. The central two planes are averaged before bilinear interpolation. The same interpolation at the 22 sector positions per radius supplies the unsmoothed comparison.

Using the positive major axis as receding, project the pressureless speed from each inward acceleration and apply the differential beam to each model separately. Form the signed QUMOND minus control contrasts before and after smoothing and report their change for both acceleration and velocity sum. The three maximum unusable flux fractions refer to the largest fraction in any contributing sightline across the triplet. A positive flux contribution from an undefined speed invalidates that sightline and its triplet. A zero-radius tracer has zero projected speed by convention. The result remains conditional on fixed geometry and a pressureless velocity proxy. It tests how beam averaging changes the predicted gap and does not infer a measured rotation curve.

## Pressure and common radial flow sensitivity

The transfer runner accepts optional `--sigma` and `--flow-amplitude` in km/s after the solver name. A positive dispersion adds a second case alongside zero. A positive flow amplitude adds both signs alongside zero. The Cartesian product keeps pressure and flow effects separable. The [streaming prescription](../../tools/ngc1744_streaming.py) uses the detected annular H I mass divided by full annulus area. Interpolate log surface density as a shape-preserving cubic in squared radius. Continue the first derivative with respect to squared radius as a constant inside the first centre. Stop at the last centre before the first empty annulus. The outer detection footprint can bias this slope.

Assuming constant thickness and isotropic constant dispersion, prescribe squared azimuthal speed as R times inward acceleration plus dispersion squared times the logarithmic density slope. Rising density increases the squared speed. Reject outward forces or nonpositive squared speeds away from the origin. Superpose a signed radial velocity increasing linearly to its input amplitude at 32 arcsec and constant thereafter. Project the radial term with sin(i) sin(phi). These choices probe sensitivity. They do not solve gas dynamics or constrain a physical dispersion or flow amplitude.

For each model and pair, transfer.csv records changes from the zero-dispersion, zero-flow result at the same morphology and triplet. A common additive velocity perturbation cancels from the linear LOS difference between models if both use identical flux weights and valid samples. Squaring velocities introduces cross terms, so the acceleration difference can change even then. The synthetic tests reproduce this distinction. Actual gas flows could differ between models and require independent constraints.

## Noise shared by opposite-side triplets

The [beam null](../../tools/ngc1744_beam_null.py) saves null.npz alongside null.csv.
Use only the masked brightness case at zero systemic offset. The HI and P3 keys
describe two separate choices of centre on the same pixels. Do not combine
the two centres as independent observations. Each triplets_kpc array lists the
complete radius triples in covariance row order. An empty array means no valid
triples.

Assume independent Gaussian centroid errors of common standard deviation s
in km/s on the fine input pixels, conditional on fixed flux, mask and geometry.
For normalized differential smoothing weights W, the sightline covariance
is s² W Wᵀ. Shared pixels therefore couple different sightlines and radial
contrasts. The [moment calculation](../../tools/ngc1744_noise.py) propagates
the resulting Gaussian through the linear LOS sum and quadratic acceleration
difference. For each centre prefix use

* s² los_cov for velocity covariance in (km/s)²
* s² accel_bias for the mean shift in acceleration in m/s²
* s² accel_cov2 + s⁴ accel_cov4 for acceleration covariance in (m/s²)²
* s² los_accel_cov for the cross covariance, with velocity on rows and
  acceleration on columns.

The covariance is about the noise-shifted mean. A Gaussian likelihood for
the squared statistic does not follow from the moment calculation.
The [tests](../../tools/test_ngc1744_noise.py) integrate correlated Gaussian
errors through fourth order and check missing light and a common offset.
Fine-map beam correlations, spectral fitting errors and uncertain masks
require separate calibration from mock cubes. No measured uncertainty or
model discrimination significance follows from the independent-pixel case.

## Correlation from the fine restoring beam

The additional HI_beam_ and P3_beam_ arrays in null.npz use the same
moment formulas and velocity standard deviation s. A sensitivity test
models fine-pixel centroid errors as white Gaussian noise smoothed by
the fine restoring beam before the differential smoothing step.
For fine beam covariance B in disc coordinates, the normalized correlation
at separation d is exp(−dᵀ B⁻¹ d / 4), from the overlap of two Gaussian
kernels. The projected covariance replaces W Wᵀ by W K Wᵀ for the resulting
pixel correlation matrix K. Compare both cases at equal marginal variance.
The two cases are alternatives and should never be added together.

The implementation factors K through a common white-noise lattice at
0.75 standard deviation spacing in coordinates transformed by the inverse
Cholesky factor of B. Kernels extend to five standard deviations beyond
each pixel, including sky outside the light mask. Each kernel has unit
Euclidean norm. The numerical tests check a rotated beam against the
analytic correlation and verify common noise across processing blocks.
The restoring beam alone cannot determine the centroid noise of a
deconvolved spectral cube. Both covariance models remain sensitivity tests.

## Model separation from the linear velocity sum

The transfer job saves transfer.json with a conditional forecast for the
HI centre. The [calculation](../../tools/ngc1744_separation.py) retains
the intersection of complete smoothed velocity triplets across both
morphologies, both controls and all requested pressure and flow settings.
Each comparison uses the same brightness and the same triplets. The
acceleration statistic shares the same data and contributes no additional
independent measurement here.

For every morphology and control, form vectors of the QUMOND prediction
minus the control prediction for all pairs of gas settings. Allow each
model to choose a different setting. For a covariance C at unit input
noise, seek a linear statistic with weights w satisfying wᵀ C w ≤ 1
and maximizing the smallest signed wᵀ gap. The zero statistic guarantees
a nonnegative lower bound. For any candidate direction the smallest
signed projection supplies a lower bound. The norm of any convex
combination of Cholesky-whitened gaps supplies an upper bound by the
Cauchy-Schwarz inequality. A constrained minimization tightens the upper
bound and supplies the direction for the lower bound. The cold pair alone
also gives an upper bound. Report both bounds even if optimization stalls.
A zero optimum rules out a common signed linear separator over the chosen
settings. Individual pairs may still differ.

The saved weights follow triplets_kpc order. Divide each unit-noise
separation by the assumed fine-pixel centroid error in km/s. Skip empty
support and covariance eigenvalue ratios at or below 1e-12. The
[tests](../../tools/test_ngc1744_separation.py) include a correlated
analytic solution and a common-flow gap erased by independent flows.
The finite scenario grid does not cover arbitrary gas dynamics. The
cold-only default gives a single-pair forecast. Neither case establishes
observational significance or a prediction from a hydrodynamic halo.

## Astra follow-up on the fixed velocity statistic

The December 14 review identified lopsided gas motion as a priority control.
An axisymmetric radial flow reverses its projected sign across the disc.
A first angular harmonic in tangential or radial motion survives summation
because projection contributes a second factor odd under a half turn.
The resulting constant and second angular harmonics can mimic gravity.
The review also flagged the assumed receding side and the separate
optimization for each control and morphology.

The [fixed-weight test](../../tools/ngc1744_lopsided.py) uses three
smooth radial bands. With f(a) = R²/(R² + a²) for disc angles in arcsec,
the bands are f(32) − f(96), f(96) − f(160), and f(160). The scales
sample the diagnostic radial range and have no fitted physical amplitude.
Within each band use a cosine and sine pair for tangential speed and
another pair for radial speed. Each pair has Euclidean norm at most A
in km/s, independently for each band, component and gravity model.
The nonnegative bands sum to at most one, bounding each in-plane
component by A. Apply the same brightness and beam before forming
the velocity contrasts.

In transfer.json the m1_response axes are triplet, band, component
(tangential then radial), and phase (cosine then sine). Contract the
original weights with the triplet axis. Twice the sum of the resulting
phase-vector norms gives m1_loss_per_kms. Opposite choices of the gas
perturbation in the two models attain the bound. The fixed signed margin
at unit noise falls by A times this coefficient. The first zero occurs
at m1_zero_margin_kms. A null threshold denotes no positive starting
margin or zero response. The [tests](../../tools/test_ngc1744_lopsided.py)
construct the extremal flow and evaluate projected velocities directly.

Before any confirmatory use, bound A independently of the test velocities.
Exclude a fixed statistic whose margin can reach zero within the allowed
range. A failed fixed direction leaves open the possibility of a different
separator. Each direction applies only to its named comparison. The
forecast assumes the positive major axis recedes. For future data use
only the sign of the unweighted mean of positive minus opposite LOS
velocities over all complete ring pairs to set one global rotation sign
for both models. Keep the geometric coordinates fixed and multiply the
observed velocities by the sign. An ambiguous sign precludes a signed
test. Include the sign selection in mock calibration because unequal
noise can correlate the difference and sum. No observed sign or
independent amplitude constraint has been used here.

## Reoptimizing after the first-harmonic stress test

The [robust contrast calculation](../../tools/ngc1744_robust.py) repeats the
search at A = 1, 3 and 5 km/s. The three values are sensitivity probes.
None represents a measured bound for NGC 1744. The reoptimized entries in
transfer.json use the same triplets as the fixed direction. Each entry
refers to one morphology, control and covariance choice.

In whitened coordinates, minimize the norm of a convex combination of
all pressure and radial-flow gaps plus the projected first harmonics.
For each band and component the allowed difference of the two
cosine-sine coefficient pairs fills a disc of radius 2A. The projection
matrix is common to the two models because the masked brightness, beam,
geometry and triplets are fixed. The norm of any feasible combination
bounds the optimal worst signed margin from above. Normalize the convex
weights and project every coefficient pair back into its disc before
computing the bound. The zero-flow upper bound also applies because
allowing more flows can only reduce the guaranteed separation.

For the lower bound evaluate the original direction, the candidate
direction from the closest point and the zero statistic. Subtract the
analytic worst phase loss from the minimum signed gap in each direction.
Save the best direction. A small upper bound rules out a useful common
signed linear contrast for the specified comparison at the assumed noise.
A small lower bound alone is inconclusive. A new direction must be fixed
before examining independent velocities. The [analytic tests](../../tools/test_ngc1744_robust.py)
cover a surviving orthogonal direction, complete loss of separation and
a closest point inside a segment of the scenario hull.
