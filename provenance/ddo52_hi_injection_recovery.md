# DDO 52 H I recovery calibration

The RAR programme targets a Physical Review Letters result. We will test whether a predeclared feature in the distribution of stars and H I produces different local acceleration responses under a pointwise empirical RAR, the 3D QUMOND field equation, and independently calibrated ΛCDM hydrodynamic predictions. The existing NFW and DC14 comparisons are fixed-source controls. The DDO 52 speeds have already been examined, so the galaxy calibrates the measurement before the test on independent targets. [Observed RAR](https://doi.org/10.1103/PhysRevLett.117.201101) · [ΛCDM hydro RAR](https://doi.org/10.1103/PhysRevLett.118.161103) · [Rotation-curve feature tests](https://doi.org/10.1093/mnras/staf2004)

## Refit of the observed natural-weighted cube

The [Grammar job](tools/ddo52_hi_refit.sbatch) pins the NRAO cube, the Iorio et al. online table, the 3DBarolo 1.8 executable and the analysis revision. The [preparation program](tools/ddo52_hi_refit.py) reads the beam from the AIPS CLEAN card, verifies a WCS-preserving spatial crop and retains all 104 spectral channels. The optical velocity convention and barycentric frame follow the archive WCS. It records the off-line spectral noise correlations as a diagnostic for later noise modelling. The crop spans about 384 arcsec either side of the optical centre, enclosing the full detected footprint used in the natural-weighted baryon model. [NRAO data](https://things.cv.nrao.edu/littlethings/ddo52/HI/) · [Baryon maps](results/ddo52_disc_map_20261203/README.md)

The fit uses the 12 released radii from 9 to 108 arcsec, the published initial geometry and systemic velocity, local flux normalization, a two-stage fit with constant second-stage angles, and the published channel broadening setting `LINEAR 0.424`. The initial mask uses a 2.5 threshold at twice the restoring beam. Products include velocity, dispersion, geometry, the radial surface-density profile, and residuals to the published rotation speeds. We report the three-ring curvature at 36, 72, and 108 arcsec for the raw rotation speeds, for these speeds with the published pressure correction, and for the speeds with a new pressure estimate. The pressure estimate uses a constant median dispersion and an unweighted fit in log pressure to Iorio et al.'s cored exponential. We also apply that pressure recipe to the released dispersions and densities to measure the effect of changing the correction formula and estimator. If the refit pressure calculation fails, the comparison retains the usable rotation measurements and reports the reason. A failed primary ring leaves the recovered curvature undefined. The pressure diagnostic is a deterministic approximation to the original Monte Carlo reduction. The 3DBarolo density profile is derived from its fit mask. Iorio et al. constructed a separate primary-beam-corrected intensity map with emission selected in at least three consecutive channels. The comparison records the fraction of the ring area recovered in the fitting mask and the surface densities with and without the undetected area to expose this difference. [Iorio et al., Sections 4 and 5 and Appendix D](https://arxiv.org/html/1611.03865#S4) · [3DBarolo 1.8 parameters](https://bbarolo.readthedocs.io/en/latest/tasks/fit3d.html)

The job requests four CPUs, 12 GiB RAM and one hour. The cropped data cube occupies about 104 MiB; the job also retains the fitted model cube and compact comparison products. The allocation runs a cube fit and writes no lagRamses snapshots. The observed refit was submitted as Grammar job 1746238.

## Paired injection and recovery

For the next step, apply the same measurement to both sets of mock data. Extend the emitting disc and velocity model beyond 108 arcsec and test that the recovered curvature stabilizes as the model is extended. Roughly 21 per cent of the H I mass in the natural-weighted input lies outside the last comparison ring. Convert the circular speed to the gas streaming speed using consistent dispersion and pressure gradients before generating emission; estimate pressure support again from the recovered quantities. Add spatially and spectrally correlated noise calibrated with line-free channels. Keep masks, beam and viewing geometry consistent with the real fit. The sensitivity test should include a radially varying projection and noncircular flows. The fixed-source QUMOND–halo force difference already changes sign across opposite major-axis sectors. [Gas footprint](results/ddo52_disc_map_20261203/README.md) · [Sector dependence](results/ddo52_fixed_field_1657967/README.md) · [Published-curve comparison](results/ddo52_score_1662465/README.md)

Use separate mock realizations to measure the recovered difference, its uncertainty, the misclassification and abstention rates, and interval coverage. The nominal natural-map QUMOND–NFW curvature gap is 0.054 dex. A statistically useful test will require credible model distributions and recovered uncertainties on this scale. Freeze the feature and model predictions before opening the independent validation velocities. Astra 6.3 recommended assessing this baseline before choosing targets and allocating the main hydrodynamics runs.

## Two-stage fit failures

3DBarolo 1.8 checks fitted rotation speeds against the velocity range of the cube. A synthetic 108 arcsec ring triggered that check. The fitter omits a rejected ring from its standard output table, but copies the first-stage parameters into the geometry regularization step. An omitted first-stage ring can therefore influence the common inclination and position angle even if all second-stage speeds appear usable. We record omissions and invalid values separately for each stage. Retain any recovered velocities for diagnosis and count a trial with either stage incomplete as an incomplete recovery in the mock sample. The pressure fit has a separate status. [3DBarolo 1.8 fit and regularization](https://github.com/editeodoro/Bbarolo/blob/1.8/src/Tasks/galfit.cpp#L600-L835)

## Local acceleration controls for DDO 52

The [scalar comparison](tools/ddo52_local_response.py) uses the archived median inward baryonic accelerations at 36, 72 and 108 arcsec. For curvature C it splits C(QUMOND) − C(empirical RAR) into C(QUMOND) − C(simple) and C(simple) − C(empirical RAR). The simple control applies the same interpolating function as the field solver to the scalar radial median at each radius. The second term measures the contribution from the choice of scalar function. The first includes the effects of the three-dimensional vector field, azimuthal averaging, boundary conditions and finite resolution. On its own it cannot identify a nonlocal physical effect.

The [Grammar runner](tools/ddo52_local_response.sbatch) compares the two gas maps on three reference grids and the full ring and two major-axis sectors in the compiled 256³ solution. It checks that the two 256³ full-ring calculations agree, reads no observed speeds and writes a compact curvature table. This exploratory control was added after the DDO 52 velocities were examined.

## Emission beyond the last fitted ring

The [outer force sampler](tools/ddo52_outer_forces.py) reads the four existing 256³ fields from Grammar job 1657967 and verifies their archived digests. It samples inward and tangential accelerations at 64 azimuths per radius in 4.5 arcsec steps out to 234 arcsec. This includes a margin beyond the largest detected deprojected H I radius of 11.37 kpc. The angular sampling interpolates the existing force grid. It preserves the original 12 fitted radii and permits an overlap check against all 96 archived radial accelerations. The [Grammar script](tools/ddo52_outer_forces.sbatch) writes a table of force-equivalent speeds and a compact array of the azimuthal forces. Gas pressure and noncircular flow remain to be modelled before projecting the velocities. The outer rings supply the emitting disc for the mock observation, while the kinematic comparison remains at 36, 72 and 108 arcsec.

## Measured field responses and outer support

Grammar job 1746239 completed in 5 s. On the natural-weighted 256³ grid, the QUMOND curvature is −0.043783 dex, compared with −0.022805 dex from the simple scalar law and −0.022773 dex from the empirical RAR. The field minus simple scalar difference is −0.020978 dex. Across the two maps and three reference grids the difference spans −0.02668 to −0.01598 dex. Its magnitude is sensitive to resolution, particularly for the robust map. The two major-axis sectors on the natural-weighted map give −0.03557 and +0.01247 dex. [Curvature table](results/ddo52_local_1746239/curvature.csv) · [Accounting](results/ddo52_local_1746239/slurm_accounting.txt)

Grammar job 1746240 completed in 29 s. All four snapshot hashes and all 96 overlapping radial accelerations passed the comparison. The new profiles reach 234 arcsec (11.685 kpc). The compact array stores inward and tangential mid-plane forces for 64 azimuths on each of 52 rings. These are gravitational accelerations. Predicting gas velocities also requires the pressure gradient and a model of streaming motions. [Radial profiles](results/ddo52_outer_1746240/products/profiles.csv) · [Forces](results/ddo52_outer_1746240/products/forces.npz) · [Accounting](results/ddo52_outer_1746240/slurm_accounting.txt)

Astra 6.3 recommended an additional control before interpreting the field difference. Apply the simple function to the local Newtonian vector magnitude, project the result radially, and use the same azimuthal statistic as for QUMOND. This isolates the contribution of using a scalar radial median as input. The paired injection test must preserve the opposing sector responses and include emission beyond the fitted boundary. Use matched viewing geometry and noise to estimate the transfer of the curvature difference, and separate realizations to estimate single-object discrimination.

## Observed recovery failure at 108 arcsec

[Grammar 1746238](results/ddo52_hi_refit_1746238/slurm_accounting.txt) finished in 9 min 49 s. [Both fitting stages](results/ddo52_hi_refit_1746238/barolo.log) rejected the 108 arcsec ring. The [recovered curvature](results/ddo52_hi_refit_1746238/products/comparison.json) is undefined. Keep this run in the denominator of recovery tests and retain the original three radii. The 11 surviving rotation speeds have an rms difference of 0.980 km/s from the published rotation speeds. At 99 arcsec the fitted and published rotation speeds are 50.47 and 50.28 km/s, while the corresponding dispersions are 0.743 and 8.03 km/s. The [profile](results/ddo52_hi_refit_1746238/products/comparison.csv) covers 99.4 per cent of the outer ring area. This fraction alone cannot establish adequate spectral coverage.

Using the released inputs, the published circular-speed curvature is −0.03260 dex and the simplified pressure estimator gives −0.02144 dex. The 0.01116 dex shift is about half the natural-map QUMOND versus empirical RAR contrast. This sensitivity concerns the estimator on published data. We could not infer a pressure correction from the incomplete refit.

The next diagnostic holds inclination and position angle at 51 and 5 degrees throughout a single fitting stage (second runner argument `fixed`). Retain the same mask recipe, starting velocities and radii. Check recovery of 108 arcsec and dispersion separately. A successful fixed fit would still require tests of the assumed geometry, channel response, masking and pressure treatment before using recovered curvatures to discriminate gravity models.

## Distinguishing geometry from spectral selection

The input and mask headers for 1746238 agree on the optical velocity axis, reference channel 53 at 397 km/s and local increment −2.58324 km/s. The fitter logged the same increment. This check leaves open how the selection of individual channels affects the dispersion.

[Iorio et al., Tables 1 and 2](https://arxiv.org/html/1611.03865#S4) give the initial angles (51°, 5°) and representative kinematic angles (55.1°, 6.5°). Use the latter pair for the first single-stage control (runner argument `published`). It is close to the 54.87°, 5.70° obtained after regularization, and avoids initializing the outer ring from a failed fit. Retain `fixed` for a sensitivity test using the initial angles.

The [mask diagnostic](tools/ddo52_mask_support.py) checks voxel equality against 1746238 before interpreting geometry changes. In each 9 arcsec annulus it uses two sectors within 30 degrees of the major axis. It projects the released streaming speed at the representative angles. For each sightline it separates the core within one published dispersion from the blue and red wings between one and two dispersions. It records channel coverage and mean signed integrated flux before and after masking, including empty sightlines. Noise selection, beam smearing and deviations from circular motion can shift these diagnostics. A mock with known input profiles is necessary to infer a dispersion bias. These windows use the published pilot data and must not be used to select the blind sample.

## Local vector control on the 256³ grid

[Grammar 1746290](results/ddo52_vector_1746290/curvature.csv) reproduced the six scalar and field contrasts from 1746239 to within 10⁻¹¹ dex. Evaluating the simple function on the local Newtonian vector magnitude and projecting onto the inward direction before taking the median shifts the full-ring scalar prediction by −0.00114 dex (natural) and −0.00408 dex (robust). QUMOND minus the projected prediction remains −0.01984 and −0.01319 dex. The corresponding positive-axis sectors give −0.03655 and −0.03519 dex, and the opposite sectors give +0.01063 and +0.01158 dex. Both reductions share the same galaxy. The result is conditional on the fixed mass map, reflection symmetry about the mid-plane, boundary conditions and mesh. We have yet to test convergence of the vector diagnostic or its recovery from channel maps.

## Known-input calibration

The [calibration runner](tools/ddo52_calibration.sbatch) takes a revision, a noise seed and an outer density scale in arcsec. For an initial diagnostic use seed 1746289 and scale 24 arcsec. The [generator](tools/ddo52_hi_calibration.py) reads the released profiles at 9–108 arcsec, interpolates the streaming speed from zero at the centre and holds both speed and dispersion flat outside the last ring. It extends the surface density exponentially to 234 arcsec. The adopted scale is a test assumption. Gas clumping and noncircular flows are absent from this smooth calibration.

For optically thin H I the projected integrated intensity follows [Iorio et al. equations 3–4](https://arxiv.org/html/1611.03865#S4). The Gaussian line includes instrumental broadening of 0.424 channel. A single spatial kernel incorporates the restoring beam and a projected Gaussian vertical scale of 2.00257 arcsec with no velocity lag. The simulator verifies integrated flux and uses the observed off-line spatial power spectrum and first three spectral correlation lags to generate stationary noise with separable covariance. No observed line emission enters the model as a signal cube. The new mask is estimated from the noisy mock.

Compare fitted streaming speed and dispersion directly with their inputs at every radius, including failed fits. The published pressure correction is external to the generated kinematics. The mock cannot establish the true pressure correction or test a gravity model. The initial single realization checks whether the fitter recovers the imposed widths. Measuring bias requires independent realizations and changes to the outer emission, geometry and noise assumptions.

## Fixed-angle fit and sensitivity of the sign

[Grammar 1746289](results/ddo52_hi_refit_1746289/slurm_accounting.txt) returned all 12 rings in 178 s with fixed angles of 55.1° and 6.5°. Both the data and mask arrays matched 1746238 voxel by voxel. The two FITS files remain on GPFS with their hashes in the manifest. The [rotation speeds](results/ddo52_hi_refit_1746289/products/comparison.csv) differ from the release by 1.64 km/s rms. At 108 arcsec the dispersion is 0.284 km/s with a reported error of 1.043 km/s, well below the released 8.04 km/s and unresolved in this fit.

The [three-ring contrast](results/ddo52_hi_refit_1746289/products/comparison.json) changes from −0.02139 dex for published rotation speeds to +0.04296 dex for the refit before either pressure correction. Applying the published drift to the refit gives +0.03070 dex compared with −0.03260 dex for the released circular speeds. This 0.06330 dex shift exceeds the 0.05391 dex nominal QUMOND–NFW gap. Re-estimating pressure from the refit gives +0.04192 dex. The sign change precedes pressure correction. These paired reductions do not measure a sampling uncertainty or establish a preference for either model.

At 108 arcsec the [mask](results/ddo52_hi_refit_1746289/products/mask_support.csv) covers 99.4 per cent of the annular area in the integrated profile but selects only 5.4 per cent of red-wing voxels in the positive major-axis sector, leaving 84.1 per cent of those sightlines without any selected red-wing channel. The negative sector retains 18.1 per cent of red-wing voxels. The defined windows follow the released streaming model. Testing the role of selection requires injection at known dispersion and a matched change of mask on the same mock cube. Do not use the sign of this pilot contrast for model selection.

## Paired selection test on the calibration cube

Use one generated cube and two fits in a single allocation. With smoothing factor 2, set [3DBarolo BLANKCUT](https://bbarolo.readthedocs.io/en/latest/tasks/fit3d.html) to 2.5 and 2.0 in that order. The lower threshold is a prespecified sensitivity test. It admits additional noise as well as faint emission. Hold the angles, initial velocities, fit weights and channel response fixed. Verify the cube hash after each fit and require a strict expansion of the selected voxel set. This comparison measures the sensitivity of the full fit to selection, including its effects on local normalization.

The [paired report](tools/ddo52_mask_pair.py) compares raw streaming-speed curvature with the injected value, records ring-by-ring errors in rotation speed and dispersion, and reports relaxed minus standard curvature. A missing ring in either fit suppresses the paired difference and sign test. Retain incomplete trials. Interpret a sign change in a single noisy cube as a diagnostic only. A causal estimate needs repeated fits at unchanged threshold to measure optimizer variability and paired trials over independent noise seeds.

## Paired field injection after calibration

The [field generator](tools/ddo52_field_pair.py) uses the two pinned force products from 1746240. It subtracts the median Newtonian radial acceleration from the NFW plus baryon profile and adds the resulting spherical halo to each Newtonian azimuth. It checks that the reconstructed medians agree with the archive. Each QUMOND and NFW pair shares exactly one noise realization and the natural-cube instrument model. The weighting argument selects the map used for gravity only.

The initial test isolates velocity information with a common smooth tracer. Its surface density in solar masses per square parsec is 3.2 (1 + c)/(c + exp(t)), with c = 1.2 and t = R/77 arcsec. For constant isotropic dispersion 8 km/s the prescribed squared streaming speed is R g minus 64 t exp(t)/(c + exp(t)) in squared km/s after unit conversion. The radial acceleration g interpolates between the ring median (response 0) and each azimuthal sample (response 1). Negative squared speeds invalidate the trial. Linear interpolation to zero speed inside 4.5 arcsec and the outer emission cutoff are explicit assumptions. The radial velocity control rises linearly to its specified amplitude at 36 arcsec. Use opposite signs in matched sensitivity tests.

This prescription tests signal transfer under assumed velocity fields. Tangential accelerations do not uniquely determine the instantaneous gas flow. The calculation omits a dynamical solution for those flows and the observed gas clumps. The spherical halo comparison remains a fixed-source control. The generator stores sector and full-ring input contrasts before instrumental convolution. Judge recovery separately after fitting, and keep the empirical calibration and these model injections distinct.

## Recovering the model difference

The [paired runner](tools/ddo52_field_pair.sbatch) takes the revision, seed, mass-map weighting, angular response fraction, radial flow in km/s and outer cutoff in arcsec. It runs three single-stage fits sequentially with the same noise. Keep the same noise within a pair. The [recovery program](tools/ddo52_field_recovery.py) checks the parameters and shared noise digest and reports QUMOND minus NFW full-ring curvature at five stages. These are the radial force, imposed streaming velocity, recovered streaming velocity, recovered velocity corrected with the imposed pressure and recovered velocity corrected with the independently fitted pressure. No published velocities enter the recovery estimator.

The fitted minus imposed streaming difference measures the change in the model gap during projection, observation and fitting. Holding fitted speeds fixed and changing the pressure correction isolates the pressure estimator's contribution. The net change compares the final corrected gap to the original force gap. A missing ring removes that realization from paired velocity comparisons. A missing pressure profile or boundary solution suppresses the estimated-pressure comparison while preserving recovered velocities. Retain all failures in the trial count. This procedure measures full-ring transfer. The input sector contrasts are available separately and the full-ring fit cannot establish their recovery.

## Major-axis sectors in mock spectra

The [sector diagnostic](tools/ddo52_sector_recovery.py) measures each side within 30 degrees of the major axis in the three 9 arcsec annuli. Both reductions integrate the same channels within 90 km/s of systemic velocity. One uses every channel in that window, the other retains only the fit mask. Each voxel contributes its signed flux density times channel width. Divide the velocity offset by the signed projection sin(i) cos(phi) for each sightline before taking the flux-weighted mean. A nonpositive total or recovered speed leaves the corresponding sector contrast undefined. Small positive totals can still produce unstable ratios, so retain the sums and counts for inspection.

The masked minus unmasked change in the QUMOND minus NFW gap measures sensitivity to selection at fixed noise and beam. The difference between the unmasked and injected gaps also includes flux weighting, finite annular width, radial flow, spectral truncation and the change from a median to a mean. A moment estimate has no independent pressure correction here. Use both sides as paired diagnostics of one galaxy.

## Astra 6.3 review after the fixed-angle refit

Raw rotation curvature shifts by +0.06436 dex between the released and refitted reductions. This difference motivates a measurement test. It does not estimate differential bias between gravity predictions. Keep DDO 52 as a pilot irrespective of the outcome.

Following the review, the injection runner includes the locally projected simple law alongside QUMOND and the fixed spherical NFW control. It applies the local function to the magnitude of the Newtonian vector before radial projection at all 52 radii and 64 azimuths. It checks the three primary-sector contrasts against [1746290](results/ddo52_vector_1746290/curvature.csv) for the selected weighting. The full-ring and sector reports compare each control separately with QUMOND. The local law tests the gravitational response at fixed baryons. It is not a third cosmology.

For each nonzero injected full-ring gap, flag a sign reversal, a recovered zero, or an absolute change at least as large as the injected gap after pressure estimation. Use the actual map-specific gap. An unavailable estimate yields no verdict. One realization tests pipeline behavior. Assess stability across paired noise seeds and plausible geometry, mask and outer emission variations before interpreting the effect. The angular response and imposed radial motion are sensitivity parameters.

Keep [NGC 1744](results/ngc1744_hi_1737671/README.md) velocities withheld while checking the centre and stellar photometry. The [NGC 2403 candidate traces](results/lcdm_photometric_zoom_1578501/README.md) constrain initial regions only. Gas dispersion and radial motions require hydrodynamic output with resolved gas at the comparison radii. Do not infer either quantity from a dark-matter parent catalogue.

## Decomposing the recovered full-ring gap

For each control let D denote QUMOND minus control curvature in dex. The change from injected force to estimated force is the sum of three entries in `net_components`. The first is D after fitting velocities and restoring the imposed pressure correction minus the injected force gap. Its difference from the raw streaming fit shift is `pressure_reweighting_dex`. This diagnostic is already included in the first term. Adding the raw fit shift directly to the pressure estimator shift would miss this reweighting.

The other two entries split the pressure estimator shift between median dispersion and density slope. With constant dispersion the correction to squared speed is dispersion squared times the negative logarithmic density slope. At fixed fitted speeds, substitute the fitted dispersion and fitted slope in both orders and average the two increments for each quantity. Subtract each control's increments from those for QUMOND. The three contributions must sum to the net shift within 1e-12 dex. If the pressure fit fails, retain the known-pressure velocity term where possible and leave the two pressure terms undefined.

This accounting allocates the nonlinear interaction equally. It cannot establish independent physical causes because the same spectra determine all three fitted quantities. A radially varying dispersion would introduce a further logarithmic derivative and require a different decomposition.

## Single-observation discrimination under the mock noise model

Freeze the calibration and test seed lists before fitting. Record every planned seed and job directory in a JSON manifest such as
```json
{"calibration": [[101, "job_a"], [102, "job_b"]], "test": [[201, "job_c"]]}
```
These entries illustrate the format only. Run [ddo52_discrimination.py](tools/ddo52_discrimination.py) with the manifest on an allocated CPU. Keep each choice of mass map, geometry, radial motion, outer radius and source revision separate. Missing jobs invalidate the aggregate. Completed fits with unusable pressure estimates remain in the trial counts.

For each model take the absolute difference between the recovered pressure-corrected curvature and the fixed force prediction. With n usable calibration seeds the two-sided interval around the prediction has half-width equal to the error of rank ceil(0.9(n+1)) in ascending order. Under exchangeable usable mock draws, the rank of a fresh error among n+1 errors is uniform after random tie breaking. Including boundary ties therefore gives at least 90 per cent marginal coverage conditional on usable recovery. Below nine usable seeds the bound is infinite (null in JSON). Nine is only the minimum for a finite interval. It gives no assurance of precise error rates.

On each held-out mock compare its single recovered value with both intervals. Call a model only when exactly one interval contains the value. Report wrong calls per attempted observation and per call, coverage among usable recoveries, and abstentions split into both, neither and failed. Score QUMOND against each control separately. A seed shared across models counts once per true model. Its outcomes are correlated across comparisons. Do not treat those outcomes as independent galaxies or use the paired difference as an observable. These intervals describe the assumed mock noise and fit procedure at fixed inputs. They exclude population variation, uncertain baryon maps and hydro model uncertainty.

## Mesh and angular sampling of the vector control

Run `sbatch provenance/tools/ddo52_force_resolution.sbatch FULL_REVISION --vector-grid` on Grammar after approval. The [reference calculation](tools/ddo52_vector_grid.py) keeps the 64 kpc periodic box and 36, 72 and 108 arcsec rings fixed. For each H I weighting it solves the discrete Newtonian and QUMOND equations on 128³, 256³ and 512³ grids. The 64 and 256 direction sets are nested in the 1024 samples of each solution. The sector boundaries remain at ±30 degrees about each major-axis direction. All five contrast columns at 256³ and 64 directions must reproduce [the compiled control](results/ddo52_vector_1746290/curvature.csv) within 1e-11 dex for all six map and sector combinations.

Read vector_grid.csv for each signed contrast and vector_drift.csv for changes in QUMOND minus the projected local law. For varied=mesh the fixed count is angular, and for varied=nphi it is the mesh width in cells. Check opposite sector signs separately at every setting. Compare the final mesh change at 1024 directions with the final angular change on the 512³ mesh and the residual itself. Stable signs can coexist with unstable amplitudes. The angular test samples the same interpolant more densely and cannot resolve additional gas structure. Neither test measures changes in the periodic boundary, the gas reduction or the velocity recovery.

## Single-cube test of opposite major-axis sectors

Use the same preassigned split as for the full ring. Run
`python provenance/tools/ddo52_discrimination.py split.json --sectors`
on an allocated Grammar CPU. The input for each completed job is the
checksummed sectors.json. Preserve the signed difference between the
positive and negative major-axis curvature measured in the same cube.
Keep the coordinate orientation fixed even if reversing it would
improve agreement. The target is the injected streaming curvature
difference before convolution. Pressure support and the assumed
azimuthal response can change it relative to the force difference.

Use the masked estimator as the primary mock diagnostic and the fixed
window to assess sensitivity to selection. Calibrate each separately
with the absolute errors of the differences. A failure on either side
makes that cube unusable for that estimator. The output retains the
failure count. Do not combine the estimators as independent evidence
or choose between them by held-out performance.

For complete calibration pairs, compare the sample variance of the
difference with the sum of the two sector variances. Their difference
is minus twice the sample covariance. The sum alone can overstate
scatter for common shifts and understate it for opposing shifts.
The covariance is undefined with fewer than two pairs. The prediction
interval uses the empirical errors directly, so it retains systematic
offsets even when the sample variance vanishes. Reuse the full-ring
decision categories and report both controls separately. This is an
exploratory DDO 52 diagnostic devised after inspection of the field
solution. A claim about a galaxy population requires independent targets.

## Where the sector signal changes

The [generator](tools/ddo52_field_pair.py) records intermediate contrasts
before adding noise. The [recovery code](tools/ddo52_sector_recovery.py)
takes QUMOND minus each control at each stage, separately on the two
sides and for positive minus negative curvature. All changes are signed
in dex. For a given model pair and aperture, read the columns in order.

| Stage | Operation relative to the previous stage |
| --- | --- |
| force_dex | Median inward acceleration at the three ring centres |
| response_dex | Interpolate between the ring median and local acceleration with the assumed azimuthal response |
| streaming_dex | Subtract the imposed pressure term from squared circular speed |
| aperture_dex | Interpolate the azimuthal speed onto the sky and take a flux-weighted mean of deprojected speeds over finite annuli |
| projected_dex | Add the prescribed radial flow along the line of sight before deprojection |
| noiseless_dex | Render the broadened line with the spatial kernel and measure its centroid within the fixed channel window |
| window_dex | Repeat on the same simulated observation with correlated noise |
| masked_dex | Apply the mask derived from that noisy observation within the same window |

For each complete path the seven increments must sum to the final
minus initial gap within 1e-12 dex. Missing centroids invalidate only
the affected values and adjacent increments. A masked endpoint can
survive even when the unmasked noisy window gives a nonpositive flux.
The clean spectrum is measured in memory. No extra FITS cube is stored.
The decomposition depends on this order. The instrument term includes
the finite spectral window, and the mask responds to the noise.

Pressure gradients change the curvature of the smooth background too.
For a synthetic flat circular speed V and a perturbation B to squared
speed only at 72 arcsec, compare with the same unperturbed tracer.
The streaming curvature increment is log10(1 + B/(V² − D72)), where
D72 is the pressure correction in squared speed units. Comparing absolute
curvatures before and after pressure correction does not isolate B.
This analytic check applies to the imposed synthetic example only.

## Noise on alternating velocity amplitudes

The [octant noise runner](tools/ddo52_octant_noise.sbatch) uses the
natural-weighted crop from 1746289 without writing another cube.
The [estimator](tools/ddo52_octant_noise.py) samples the 24 sky positions
of the beam calculation by bilinear interpolation. Do not smooth the
restored cube a second time. Fix the centre of each spectral window
from the published rotation speed projected at the adopted angles.
Use half-widths of 16 and 24 km/s and the optical channel widths.
These are sensitivity choices for a calibration galaxy.

Use the stationary spatial autocovariance of the line-free channels,
including the four interpolation weights at each end of every pair.
The separable noise model uses the observed median channel RMS and
spectral correlations through lag three, with higher lags set to zero.
For intensity I, channel weights w and velocity v, set F = sum(w I)
and c = sum(w I v)/F. The centroid derivative is w (v − c)/F.
Contract both derivatives against the spectral covariance and multiply
by the spatial covariance for each aperture pair. Propagate the full
matrix through the alternating ring weights and then the radial bend.
The constant systemic velocity cancels. Noise shared by two rings
need not cancel when the channel windows differ.

Require F divided by its propagated standard deviation to reach five
in all eight directions for a ring. Retain every failed direction in
the support report. Omit the bend uncertainty if any ring fails.
Report both window choices even if only one has complete coverage.
The linearized noise estimate conditions on the measured spectra.
Selection, velocity-window truncation, pressure, geometry and streaming
can introduce additional errors. Compare only with natural-map
line-of-sight statistics after matching the spectral estimator.
The unblurred differential in-plane RMS cannot be divided by the
centroid uncertainty to obtain a detection significance.

### Comparing predictions through the same spectral windows

The optional `--matched` argument to the octant noise runner adds
[model spectra](tools/ddo52_octant_spectra.py) at the same subpixel
positions. For each sky pixel contributing to a bilinear sample,
evaluate the convolution with the projected thickness and restoring
beam. Sum the resulting spectra with the bilinear weights before
forming the centroid. Interpolating normalized velocities instead
would give the wrong weight to faint pixels. Synthetic tests compare
all channels against the full convolution of three mock cubes.

Use the natural mass map and the smooth pressure-supported tracer
from the paired injection experiment. Set radial flow to zero and
test both the azimuthal median and the local radial force. Adopt a
dispersion of 8 km/s and include the instrumental width once. The
common tracer isolates velocity differences and omits H I clumping.
The local-vector control uses the radial projection of the boosted
Newtonian vector. The NFW control has a fixed spherical halo.

Each row reports QUMOND minus one control for the entire channel
range and for a window centred on the published streaming model.
Report the smallest fraction of flux retained across the 24 positions
for each prediction. For complete observed support and nonsingular
covariance C, report the noise-only distance sqrt(d^T C^-1 d) for
the three windowed differences d and the signed ratio for the bend.
Omit both if the smallest eigenvalue is at most 1e-10 times the
largest. Both quantities condition on the same pilot spectra and
exclude model scatter, systematic offsets and noncircular motion.
Neither statistic measures agreement with observed velocities.
No mock cubes or snapshots are saved.

### Pilot residuals and shared spectral channels

The matched runner also writes `residuals.json`. Subtract the predicted
alternating velocity from the observed value on each fully supported
ring. Store a null for an incomplete ring and omit the corresponding
three-ring bend and covariance-weighted norm. The two controls share
one QUMOND prediction. The residual norm uses only the linearized
centroid noise and has no calibrated model-selection threshold.

Report the change in each residual from the 16 to the 24 km/s
half-window. Both measurements use the same cube. Subtract the
narrow-window centroid gradient from the wide-window gradient at
each aperture before propagating spatial and spectral covariances.
Identical channel selections then give zero variance for the change.
Only rings supported in both windows have a reported change.
A shift can reflect line shape, noise, selection or the smooth
tracer approximation. Never count agreement across windows as
independent replication.

Astra recommended a channel-level injection test before opening
independent galaxies. Inject each gravity prescription in turn and
allow the competing model to refit continuity-constrained third
harmonics. Compare the line profiles across the same beam and
correlated noise in both windows. If streaming reproduces the profiles,
seek independent constraints on noncircular motion before examining
validation velocities. The present centroid tests leave the profile
question open.

### Bidirectional channel injection and continuity

Pass `--profiles` to the octant noise runner to write `profiles.json`.
The [experiment](tools/ddo52_profile_flow.py) generates 16 cases from
two injection directions, two channel windows, two alignment choices
and clean or noisy spectra. Both models are refitted for every case.
The one Gaussian realization uses seed 1746289, the measured spatial
covariance and the three spectral lags. Each fit uses the Cholesky
factor of the covariance restricted to the selected aperture-channel
pairs. Sharing the noise makes comparisons paired. The 16 cases
cannot establish classification rates.

Use the smooth axisymmetric tracer and the full local force response
with the same pressure prescription as the paired cube. Remove the
sampled third harmonic of the initial azimuthal speed on each force
ring. For each fit add a complex radial flux F = R Sigma u_R with
azimuthal coefficient i F' / (3 Sigma). The two terms obey linear
continuity for harmonic three. No density pattern speed enters for
an axisymmetric tracer. The other harmonics remain prescribed.
The Hermite basis fits complex values and derivatives at 36, 72 and
108 arcsec with zero value and slope at 0 and 234 arcsec. Normalize
each knot value by R Sigma and each slope by 3 Sigma. The injection
sets all twelve free coefficients to zero.

The aligned diagnostic shifts the intrinsic flux-weighted mean of
each beam to the same published window centre before sampling the
Gaussian line, including during each trial fit. A uniform translation
within a beam disappears while a velocity gradient can alter the
profile. Alignment uses known synthetic means. Applying alignment
to noisy data would require estimating the shifts and their covariance.

The nonlinear optimizer starts from zero. Inspect convergence, Jacobian
rank, knot RMS and peak added projected speed before interpreting a
residual. The speed diagnostic covers the fitted flux contribution
only. An unconstrained fit can require implausible velocities and
a local optimum cannot certify a global separation. A fixed NFW halo,
smooth tracer and fixed dispersion limit the interpretation to a
pilot sensitivity test.

### Allowing streaming in both gravity models

The joint_profiles entries in profiles.json compare two noiseless
model spectra after whitening by the same channel covariance. Both
discs can move away from zero flow. Each disc has a separate bound on
the in-plane RMS at the three knots, using the equal-radius convention
of the [native zoom analysis](rar_zoom_equal_gbar.md). For the twelve
real parameters x the RMS equals ||x|| / sqrt(6). Each complex velocity
amplitude contributes half the squared modulus to the azimuthal mean
square and the radial average divides by three. The difference of the
two flows can reach twice the single-disc cap. The trial caps of 0.25,
0.5, 1 and 2 km/s form a sensitivity grid. No population prior or upper
limit from simulated galaxies has been applied. The knot bound leaves
the flow between knots unconstrained. Inspect the peak additional
line-of-sight speed and the fitted coefficients alongside each norm.

For each alignment and window, minimize half the squared whitened
distance in the 24 parameters with separate unit-ball constraints.
Scale each parameter block by sqrt(6) times the trial cap. The channel
derivatives enter with opposite signs. Project each candidate onto
the allowed balls and evaluate the nonlinear spectra again. Keep
the best feasible solution from the current or smaller caps. The
resulting distances are upper bounds on the minimum separation.
A small value exhibits two allowed flows with nearly coincident
spectra. A large value cannot establish separation, even after local
convergence. A small distance also gives no frequency of such flows
in real galaxies. Each fixed NFW comparison retains the restrictions
of the injection experiment.

The [synthetic tests](tools/test_ddo52_profile_flow.py) include a
two-channel problem with an analytic residual floor and an independent
replay of the fitted spectra through the full covariance. No measured
DDO 52 separation follows from the synthetic cases.

### A lower bound for the nonlinear channel distance

The joint profile rows also include lower_norm. Let C = L Lᵀ be the
selected noise covariance. For any unit vector d the whitened distance
is at least the signed spectral difference projected onto w = L⁻ᵀ d.
The analysis evaluates directions along the whitened differences at
zero flow and at the best feasible solution. A zero difference gives a
zero bound. The fitted direction remains valid even after an unsuccessful
local optimization because the inequality holds for every direction.

For one model let f be the signed projection with the appropriate sign
for the difference. Pixel p has mass weight m and velocity derivative
b with respect to the twelve coefficients. Intrinsic centroid alignment
subtracts the weighted mean derivative before forming b. The absolute
second derivative of a unit-area Gaussian with dispersion s is bounded
by 1/(√(2π) s³). For every aperture-channel pair sum the matrices
|w| |m| b bᵀ/(√(2π) s³) over pixels, then sum over pairs. The largest
eigenvalue K bounds the absolute curvature along any unit direction.
For a coefficient ball of radius R and gradient g at x, the projected
flux over the whole ball is bounded below by

    f(x) − g·x − K (R² + ||x||²)/2 − R ||g + K x||.

The expression follows by expanding the quadratic Taylor lower bound
and minimizing the linear term on the ball. Add the two model bounds
for a common projection, take the larger of the two direction results,
and clip at zero. The bounds use floating-point arithmetic. The
analytic tests cover a two-channel linear problem and a Gaussian
channel with an exact overlap threshold. A zero lower bound can reflect
loose curvature control. A positive lower bound applies only to the
specified flow family, caps, tracer, covariance and halo. The bounds
describe distances between model spectra without a detection threshold
or a calibrated significance for the observed galaxy.

### Conditional Gaussian minimax error

For one fixed channel selection, assume additive Gaussian noise with
known common covariance and a single noisy vector. Allow randomized
classification and maximize error over both model labels and all
admissible flows. Any feasible pair at whitened distance U gives a
lower bound Φ(−U/2) on the optimum worst-case error by the equal-prior
two-point testing problem. A uniform projected gap L supplies an upper
bound Φ(−L/2) by thresholding halfway between the two projected bounds.
Use a fair coin for L = 0. A lower bound on Euclidean distance alone
would not supply the common direction required for the upper risk bound.
The code reports both limits under gaussian_minimax_error. The result
is conditional on the tracer, gas model, fixed halo, noise law and RMS
caps. Alignment assumes known intrinsic shifts. Estimated shifts and
covariance, window selection and misspecification require separate
calibration. No DDO 52 observed classification has been made.

### Forecast without published rotation speeds

The --profiles experiment uses the published rotation speeds to centre
both windows. The separate --forecast mode of ddo52_octant_noise.sbatch
omits comparison.csv from the archive and calls
[ddo52_profile_forecast.py](tools/ddo52_profile_forecast.py).
The pilot retains the adopted systemic velocity, geometry, H I mass map,
three radii and fixed force models. No independent validation galaxy
enters the pilot. The FITS digest covers the full file for provenance.
The forecast samples pixel intensities only in the noise planes.

Every aperture uses channels 21 through 84 inclusive in zero-based
indexing. The calibration uses channels 4 through 17 and 88 through
99. The nearest calibration channel lies four indices away, beyond
the three retained spectral lags. The assumed covariance therefore
has no cross term between the two sets. The truncation gives no
empirical guarantee of independence. All 24 apertures use all 64
forecast channels without a measured flux cut, centroid alignment or
a choice between windows. A synthetic cube raises on any attempt to
sample the central band or guard planes in the analysis.

The output forecast.json describes the conditional model distance and
Gaussian error bounds for a single vector of 1536 fluxes. The calculation
uses the measured noise covariance as fixed. The separation can depend
on the adopted systemic velocity, gas width, halo, tracer and smooth
flow basis. The H I mass map itself uses observations. Removing the
published rotation speeds from channel selection does not make DDO 52
an independent test or measure agreement with the observed line shapes.

## Testing a frozen classification rule under changed mock physics

The [scorer](tools/ddo52_discrimination.py) accepts an optional top-level
`held_changes` object alongside the existing calibration and test lists.
For example, set `"held_changes": {"radial_kms": 2.0}` to test a predeclared
2 km/s radial flow after calibration at zero flow. Set the calibration
configuration, test change, source revision and two disjoint seed lists
before inspecting recovery. Without the object the same configuration and
predictions are still required across all seeds.

Only weighting, response, radial_kms and cutoff_arcsec may change. Every
declared value must change and match the test configuration. Keep one
configuration within each split. Require unique seeds and noise digests
across both splits. The full-ring force prediction cannot change with gas
kinematics alone. The sector streaming prediction can change with response.
For either statistic the calibration predictions and calibration errors
alone set the intervals. The held predictions are recorded for diagnosis
and never recenter a band. A moved target can therefore be misclassified
even with perfect measurement. Interpret the error as failure of the
frozen rule under the changed conditions.

The nominal 90 per cent rank argument applies only under exchangeable
usable draws. It provides no coverage guarantee after a physics change.
For each direction and control the scorer also gives pointwise two-sided
95 per cent Clopper-Pearson limits for wrong calls per attempt, abstentions
per attempt, wrong calls per decision and coverage per usable recovery.
Zero denominators give null. The limits assume independent identically
distributed test seeds conditional on the common calibration and fixed
test scenario. They do not cover calibration variability, multiple
comparisons, or the galaxy population. Control pairs and estimators reuse
the same noise and cannot be pooled as independent observations.

## First paired pilot and ring diagnostics

Use one development seed 521501, natural weighting, angular response 1,
zero radial velocity and an outer cutoff of 234 arcsec. Reserve the seed
for diagnosis. Exclude the pilot from calibration and held-out scoring.
The projected field is a prescribed sensitivity experiment. All three
models use the same noise realization and fixed representative angles
55.1 and 6.5 degrees. Three 104 by 512 by 512 float32 cubes require
312 MiB in total before masks, fit products and logs. The reference
single fit directory occupied 268 MiB including the input cube.
Allow roughly 1 GiB for the paired run and check actual usage afterwards.

At each of the twelve fitted radii record the square root of the median
squared azimuthal speed over 64 samples. Squaring and dividing by radius
recovers the streaming acceleration used by the full-ring statistic.
Also project the input flow onto the line of sight and remove systemic
velocity and the inclination factor. For uniform azimuthal sampling the
remaining field is v_phi cos(phi) + v_R sin(phi). Record twice the mean
product with each sine and cosine at orders one and three. The first
cosine coefficient is an ideal rotation estimator before beam, mask,
finite aperture and fit weighting. An imposed second harmonic in v_phi
contributes to both first and third harmonics in projection.

Report fitted rotation minus each reference and fitted dispersion minus
the injected intrinsic dispersion in km/s. A missing ring leaves null
residuals at the original index. Keep the usable rings for diagnostics,
including the outermost 108 arcsec ring when available. The difference
between the two input references measures a projection and weighting
effect. The residual relative to the first cosine still includes
instrument, noise and estimator effects. Neither residual alone isolates
a cause for the unresolved observed line width.

## Smooth acceleration control for spurious curvature

Append `--smooth-null` to the six field-pair arguments to include a
fourth cube. The default remains three fits. Budget one extra fit and
104 MiB of raw cube storage plus fit products. Reassess wall time and
space before submitting the expanded experiment. All four injections
use common noise. The null has constant inward acceleration on the
sampled rings and circular speed 40 km/s at 108 arcsec. The chosen
normalization defines a sensitivity test. The generator subtracts the
same pressure correction before projection and the recovery estimates
pressure from the fit. Only the input force has guaranteed zero log
curvature. The control shares the central interpolation and outer cutoff
with the three model injections.

Use the full-ring discrimination manifest and include the null for every
seed. Count only test seeds for null rates. For each seed compare the
absolute recovered pressure-corrected curvature with 0.054 dex, the
nominal natural-map force gap. The fixed triple is 36, 72, 108 arcsec.
Also count a single exceedance if any of the six equally spaced triples
with spacing at least 36 arcsec on the twelve fitted rings reaches the
same threshold. The search covers only those six windows. A crossing
measures a spurious feature at the reference amplitude and carries no
model-selection significance. Report both the all-seed fraction and
the usable-fit fraction with pointwise exact binomial limits. Incomplete
rings and failed pressure estimates remain in the all-seed denominator.
An incomplete job stops scoring. Independent seeds are required across
jobs. Shared windows and shared cubes within a seed supply no additional
independent trials. No null rates have yet been measured.

## Recovering the strongest injected curvature

The full-ring report now stores six signed force contrasts per model,
using the same windows as the smooth control. At each radius the angular
response rescales deviations from the median by a nonnegative factor.
The median therefore stays fixed. Restoring the known pressure term to
the median squared streaming speed recovers the injected circular speed
squared. The independently estimated pressure enters the recovered scan.
The 36, 72, 108 arcsec contrast must reproduce the original primary value.

For each fixed test scenario, choose the unique largest absolute injected
contrast before inspecting the fitted velocities. Leave the target
undefined for a zero signal or an absolute tie within 1e-12 dex. At the
chosen window report mean signed error (recovered minus injected), root
mean squared error and correct-sign count over usable test fits.
Separately locate the largest absolute recovered contrast. Classify a
tie or zero as ambiguous, a changed centre as displaced, a sign reversal
at the same centre as opposite, and a matching sign at the same centre
by whether the width also matches. Count exact window and sign matches
over all test seeds, including failed fits in the denominator. The
pointwise binomial limits assume independent test seeds.

Apply the same diagnostics to QUMOND minus each control using matched
noise and only complete pairs for the errors. A paired contrast measures
signal transfer and can cancel shared errors. A single observed galaxy
cannot provide both members of such a pair. The largest-window match
has no minimum amplitude cut and measures localization conditional on
the adopted input fields. Smooth-null exceedances and single-observation
classification remain separate diagnostics. The six windows share rings
and supply one search outcome per seed. DDO 52 remains a pilot.

## Frozen natural-map experiment

The [seed plan](ddo52_natural_split.json) fixes the generator revision,
four injections, settings and split before fitting. No jobs are authorized
by the plan. Development seeds 521501 and 1746289 are excluded from both
groups. Use 19 calibration realizations (rank 18 when all succeed) and
36 independent test realizations. With zero events in 36 attempts the
two-sided exact 95 per cent upper limit is 1 − 0.025^(1/36), about 0.097.
The bound applies to one prespecified rate. Conditional rates have fewer
trials after failures or abstentions.

Use the pinned generator and runner together. After execution map seeds
to job folders in plan order in the separate manifest. Run the current
ddo52_discrimination.py with the manifest and
`--plan provenance/ddo52_natural_split.json` for the full-ring report
and repeat with `--sectors` for the sector report. Both record the plan
and manifest digests. Keep the original plan if a pilot changes the design
and register a new plan before a new experiment. At roughly 1.5 GiB per
job the full design could occupy about 83 GiB. Reassess measured pilot
cost and retention before requesting a production allocation.

### Frozen split execution

Grammar array 1765014 runs the 55 fixed seeds in plan order with
at most four simultaneous trials. Each trial uses four CPUs and retains
the injected cubes, fit products, and compact diagnostics. The observed
development storage was 1,122,937,182 bytes. The trial limit is
1.5 GiB, giving a total budget of 82.5 GiB for the array. The free
space check before submission exceeded the full budget. These are mock
H I cubes and no RAMSES snapshots are written.

The [array runner](tools/ddo52_natural_array.sbatch) records the plan,
seed, split, and individual Slurm job ID for every trial. Grammar
job 1765015 runs [the scorer](tools/ddo52_natural_score.sbatch) after
the array finishes successfully. It verifies all 55 task receipts,
constructs the manifest in the fixed plan order, and uses the existing
independent-seed scorer for the full rings and sectors. No trial is
dropped from the frozen split. The development run remains separate.

## Supplementary four-way decision on the fixed full-ring contrast

The seed plan and the pairwise scores remain unchanged. The supplementary
unique_qumond output uses the primary 36, 72, 108 arcsec contrast only.
Calibrate a fourth interval around zero with absolute recovered errors
from the smooth calibration cubes using the same 90 per cent rank rule.
The six-window null exceedance tally continues to use test seeds only.

For a single pressure-corrected measurement, record the unique accepting
model, multiple matches, no match, failure, or insufficient calibration.
An unavailable band blocks every unique decision. With finite closed
bands, check all distinct endpoints and one interior value in each gap
between successive endpoints. Membership is constant within each gap.
If no value belongs exclusively to the QUMOND band, the fixed statistic
cannot uniquely select QUMOND under the calibrated rule, even with an
unlimited test sample. No test measurement influences this check.

Record QUMOND-only calls separately for each injection. Count a false
call on any control once per shared noise seed. The conservative tally
also counts any failed control or unavailable calibration as adverse.
Paired clean recovery requires a unique QUMOND call on the QUMOND cube,
three usable controls, and no QUMOND-only call on a control. Multiple
or empty matches on controls are permitted. The paired tally measures
performance on a mock ensemble. Only one measurement enters a decision
for a single galaxy. All rate denominators include every test seed.
Pointwise exact binomial intervals assume independent test seeds given
the calibrated bands. No joint coverage or cosmological significance
follows from the nominal interval level. No mock rates have been measured.

## Distinguishing gradient projection from stencil mismatch

Astra recommended projecting onto the range of the fourth-order
gradient, separating the mean and derivative null modes, and repeating
the ring statistic after each field change. The [projection analysis](tools/ddo52_projection.py)
uses the periodic reference field. For a Fourier angle q in each
direction define s = sin(q), g = s (4 − cos(q))/3 component by
component, and L = 4 sum sin²(q/2). For the grid vector
b = (nu − 1) g_Newton, the implemented excess is g (s dot b)/L
away from the mean. Orthogonal projection gives g (g dot b)/(g dot g)
where g is nonzero. The two operations differ even for a longitudinal
mode. At four cells per wavelength along an axis the first response
is 2/3 while the second is unity. A discrepancy from the local law
alone cannot identify a nonlocal physical signal.

The output starts with the local law evaluated after ring interpolation.
Successive changes use the grid boost before interpolation, remove the
mean, remove the seven remaining derivative null modes on an even mesh,
retain the projected excess, and restore the implemented field solution.
The Newtonian field stays fixed. Each stage recomputes the radial medians
and logarithmic contrast for the full ring and both sectors. The five
signed changes sum to the field minus local contrast. The partition
depends on the reference gradient and order of operations.

For each non-null mode, let K = g sᵀ/L. Define P₂ and P₄ as the
orthogonal projectors along s and g, respectively. Then K P₂ = K
and P₄ K = K. P₂ selects the input component seen by the divergence.
P₄ selects the output space of the force gradient. Both projectors
vanish on the eight constant or alternating modes. The [zoom
projector](tools/rar_zoom_field_split.py) supplies P₂ on the same
filtered cube. The column p4_minus_p2_dex measures the curvature
difference between the two projected fields. Changing from P₂ to P₄
adds the difference to the projection term and subtracts the same
difference from the operator term. The three alternative columns
do not contribute extra terms to the five-stage sum.

The two projectors obey a mode-by-mode bound. Weight each component by
sᵢ²/(sᵀs) and write xᵢ = (4 − cos qᵢ)/3. For 1 ≤ xᵢ ≤ M,
the inequality (xᵢ − 1)(xᵢ − M) ≤ 0 gives
⟨x²⟩ ≤ (1 + M)⟨x⟩ − M ≤ (1 + M)²⟨x⟩²/(4M).
The squared operator norm of P₄ − P₂ equals the squared sine of the
angle between g and s, or 1 − ⟨x⟩²/⟨x²⟩. The norm therefore cannot
exceed (M − 1)/(M + 1). The bound is 1/4 over the grid (M = 5/3)
and 1/7 for |qᵢ| ≤ π/2 along every axis (M = 4/3). Neither bound
controls the error of a logarithmic contrast of sector medians.

Grammar 1751256 used
`sbatch --mem=48G --time=02:00:00 provenance/tools/ddo52_force_resolution.sbatch FULL_REV --projection`.
Both H I maps use 128, 256 and 512 cells per side at 64 kpc and 512
at 128 kpc. The 256 results must reproduce the local and field
contrasts from job 1746290. Only small tables, logs, and provenance are saved.
The synthetic checks separate gradient, curl, mean and alternating
modes and compare the alternating power with real-space sublattice
averages. A physical interpretation still requires a converging
spherical control, stable projection shifts across grids and boxes,
and small operator and interpolation shifts. The
[measured changes](results/ddo52_projection_1751256/projection_stability.csv)
still depend on resolution.

### Compact spherical control for the periodic projection

The same projection job now writes projection_sphere.csv on the four
grids. The control uses the three DDO 52 physical radii and a fixed
outer radius R of 16 kpc. Write u = r/R. Prescribe the inward field
g_N = a0 u (1 − u²)^6 for u < 1 and zero outside. In code units
with G = 1 the density contrast follows by differentiating r² g_N,

    rho = a0 (1 − u²)^5 (3 − 15 u²) / (4 pi R).

The negative outer contrast compensates the central overdensity.
The enclosed perturbation vanishes at R. Both the Newtonian field
and the locally boosted field vanish beyond R. The radial boost
is a gradient with zero mean over a centred box. A constant exterior
potential therefore gives a periodic continuum solution without an
image force. The exact inward QUMOND acceleration inside the sphere
is g_N/2 + sqrt(g_N²/4 + a0 g_N). This manufactured contrast is not
a galaxy mass model. Sampling at cell centres leaves a small residual
mean, recorded as the absolute net mass divided by the integrated
absolute mass before the periodic solve subtracts the mean.

The output compares numerical QUMOND and projected curvature to the
analytic value by sector. Maximum radial errors and tangential leakage
use the analytic radial acceleration at each of 64 directions on each
ring and are reported over all directions together. The measured
projection term can be nonzero on a finite mesh even in spherical
symmetry. Do not subtract the spherical bias from the disc response.

The synthetic test in tests of the projection module uses a smaller
32 kpc box, R = 12 kpc, and 2, 4 and 6 kpc rings. It checks decreasing
absolute errors and field versus local differences from 32 to 64
cells per side. The DDO 52 grid sequence remains unmeasured.

### Which DDO 52 comparisons already have resolution evidence?

The [scalar table](results/ddo52_local_1746239/curvature.csv) uses the
simple function on each ring median. At 64 kpc the full-ring field
minus scalar curvature is −0.01812, −0.02098 and −0.02293 dex for
natural weighting, and −0.01598, −0.01727 and −0.02668 dex for robust
weighting, in order of increasing resolution. The robust change grows
on the finer step. The common sign gives no continuum error bound.

The [vector table](results/ddo52_vector_1746290/curvature.csv) uses
the local vector function before the radial median. The compiled
256³, 64 kpc samples give the following field minus vector differences.

| H I weighting | Full ring (dex) | Positive axis (dex) | Negative axis (dex) |
| --- | ---: | ---: | ---: |
| Natural | −0.01984 | −0.03655 | +0.01063 |
| Robust | −0.01319 | −0.03519 | +0.01158 |

Both input and output checksum manifests passed for jobs 1746239 and
1746290. Both maps show opposite signs in the two sectors on one grid.
The separate vector calculation below varies the mesh and period.
Both reductions share the same galaxy.

The new projection_margins.csv table uses one row per grid and map.
Write D₊ and D₋ for the field minus vector contrasts in the two
sectors. At each radius take the log of the ratio of the two medians.
Allow each log ratio to change independently by at most ε dex.
The contrast weights sum to zero and have absolute sum two. Hence
the sharp limits on the change of a single D and of D₊ − D₋ are
2ε and 4ε. Alternating signs across radii attain the first limit.
Reversing all signs in the other sector attains the second.

| H I weighting | D₊ − D₋ (dex) | First zero in either sector (dex per ring) | First tie between sectors (dex per ring) |
| --- | ---: | ---: | ---: |
| Natural | −0.047180 | 0.005313 | 0.011795 |
| Robust | −0.046772 | 0.005790 | 0.011693 |

The arithmetic uses the unrounded job 1746290 values above. Preserving
both signs requires ε strictly below min(|D₊|, |D₋|)/2 for a worst-case
guarantee. Preserving the ordering requires ε below |D₊ − D₋|/4.
A radius-independent offset cancels separately in each sector.
The thresholds quantify sensitivity. They give neither measured
discretisation errors nor uncertainties on observed speeds.

The projection runner also writes projection_stability.csv. Each row
pairs all four grids for one map, aperture and term. For the signed
positive-minus-negative contrast, subtract sector curvatures on the
same grid before comparing grids. Keep both individual sectors since
a nonzero difference can arise with two equal signs. The fine step
compares 512³ with 256³ at 64 kpc. The box step compares 512³ at
128 kpc with 256³ at 64 kpc, holding the cell width at 0.25 kpc.
The strict sign flags include the coarse grid. A zero fails the flag.
The four sphere entries are independent diagnostics of the numerical
method, with no correction applied to the disc. The output checks
coverage and closure of all five increments before reporting changes.

### Sector comparison on four periodic grids

[Grammar 1751256](results/ddo52_projection_1751256/README.md) reproduces
the compiled reference on the original mesh. The independent discrete
calculation retains D₊ < 0 < D₋ in all eight grid and map combinations.
The entries below give D₊ − D₋ in dex.

| Weighting | 128³, 64 kpc | 256³, 64 kpc | 512³, 64 kpc | 512³, 128 kpc |
| --- | ---: | ---: | ---: | ---: |
| Natural | −0.03862 | −0.04718 | −0.05109 | −0.04697 |
| Robust | −0.04980 | −0.04677 | −0.05310 | −0.04647 |

Doubling the period at 0.25 kpc per cell changes the difference by
+0.00021 and +0.00030 dex. Halving the cell width instead changes
the difference by −0.00390 and −0.00633 dex. For robust weighting the
last refinement reverses the previous change and increases the magnitude
of the change. The isolated fourth-order projection contribution moves
from −0.00655 to −0.02970 dex on the same step. A stable sign of the
total difference cannot establish a converged nonlocal contribution.
The comparison uses the QUMOND field and a local vector law. No separate
velocity measurement on either side of DDO 52 enters the calculation.

## Signal lost from the calibration line wings

The paired calibration runner records a SHA-256 digest of the noiseless
float32 signal before adding noise. After fitting both masks, the scorer
reconstructs the signal in memory from the same archive and cube geometry
and checks the digest before scoring. No extra signal cube is stored.
The signal_response rows in paired.json use both major-axis sectors at
all twelve radii. At each pixel subtract the projected ring velocity
including the systemic offset. Use the same core and blue and red wing
windows as mask_support.csv, with the injected ring dispersion as scale.

For each window, weight intensities by channel width. Report the fraction
of injected flux retained, the mean lost signal per sightline, and the
mean signed noise retained per sightline. Noise here is the saved noisy
cube minus the injected signal, including float32 rounding. A mask selected
from the noisy cube can preferentially retain positive noise. Over the
combined window within two dispersions, compare the flux-weighted centroid
and rms width about the centroid before and after applying the mask to
the noiseless signal. Empty selections give null masked moments and shifts.
The moments measure truncation of a projected beam-convolved line, not an
intrinsic gas dispersion or a fitted rotation speed. A change in the fit
can also reflect weighting, normalization or optimizer variability. The
single-seed test cannot establish the cause of the observed sign change.
