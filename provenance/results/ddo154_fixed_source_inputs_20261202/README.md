# DDO 154 axisymmetric LagRamses source

The two density tables give a fixed source for the Newtonian baryon-only diagnostic and the QUMOND field solve. They use a 64 kpc code length, density unit of 10⁻²⁴ g cm⁻³, and the file format accepted by the LagRamses `gravity_type=-5` source. The [source contract](source_contract.json) records the inputs and the four required exponential-height and gas-taper parameters. The [converter](../../tools/ddo154_prepare_fixed_source.py) regenerates the tables directly from the observational data.

## Stars

The stellar profile comes from the public SPARC `DDO154.dens` decomposition, with 82 radii from 0.01273 to 5.86341 kpc and zero bulge intensity. The public archive identifies this decomposition as uncorrected for inclination. Its radial integral, interpreted on circular disc radii, is 5.81 × 10⁷ solar luminosities at 3.6 μm. We normalize the profile shape by 0.9123 to the aperture luminosity of 5.30 × 10⁷ solar luminosities in the SPARC catalogue, 4.04 Mpc. This choice preserves the catalogue luminosity under the adopted axisymmetric geometry. The stellar normalization uses photometry alone. The original sky profile `DDO154.sfb` is preserved with the decomposition under `data/sparc/ddo154_photometry/`. [SPARC photometry and decompositions](https://astroweb.case.edu/SPARC/) · [SPARC catalogue](https://astroweb.case.edu/SPARC/SPARC_Lelli2016c.mrt)

At M/L = 0.5, the total stellar mass is 2.65 × 10⁷ solar masses. The stellar exponential scale height is 0.1045 kpc, from SPARC's relation for the catalogue scale length of 0.37 kpc. The density holds the first measured value to the centre and ends at the last tabulated radius. Comparing the resulting Newtonian stellar force with the published SPARC stellar contribution remains an independent check. [SPARC mass-model method](https://arxiv.org/html/1606.09251#S3.SS3)

## Atomic gas

The gas uses the intrinsic Iorio et al. profile, represented as the measured densities in midpoint annuli at 4.04 Mpc. The inner annulus extends to the centre and the last edge is 397.5 arcsec (7.786 kpc). LagRamses linearly interpolates its input tables, so each annular step is represented by two points 2 × 10⁻⁶ kpc apart. The conversion preserves the continuum annular mass to within a relative tolerance of 10⁻¹⁰. The final step goes to zero and defines this candidate's outer truncation. Its exponential height of 0.2 kpc is an assumed pilot value. [Iorio inputs](../ddo154_littlethings_inputs_20261202/README.md#published-tilted-ring-profile-from-iorio-et-al)

Angus et al. (2012) already solved the three-dimensional QUMOND field for DDO 154 using THINGS and found sensitivity to gas thickness, including a fit with a 0.65 kpc gas scale height. Hoffman et al. (2001) inferred a height of about 0.7 kpc near 4.5 kpc using the observed line width and a spherical-halo interpretation. These values motivate testing a thicker, radius-dependent gas layer before drawing physical conclusions from the 0.2 kpc pilot. The Hoffman estimate depends on the assumed restoring force, and the Angus value comes from a rotation-curve fit. [Angus et al., Section 5.1](https://doi.org/10.1111/j.1365-2966.2012.20532.x) · [Hoffman et al., Section III](https://arxiv.org/html/astro-ph/0107484)

The truncated annuli contain 2.40 × 10⁸ solar masses of H I, or 3.19 × 10⁸ after the single helium factor of 1.33. Scaling Iorio et al.'s independently integrated total H I mass from 3.7 to 4.04 Mpc gives 2.99 × 10⁸ solar masses. The difference leaves the treatment of the emission outside the adopted annular model and the profile normalization as sources of uncertainty. The density here retains the published ring values. The [gas-force sensitivity comparison](../ddo154_hi_annuli_1595549/README.md) also includes the two moment maps and an exponential outer continuation.

The tables define a candidate radial mass source. They omit the detailed sky morphology and warp and have yet to be tested by the compiled LagRamses solver. The geometry and forces at the observed radii still need a grid and box-size comparison. A ΛCDM prediction also requires an independently constrained CDM halo.

## Compiled field comparison

The [Grammar runner](../../tools/ddo154_fixed_field.sbatch) uses the CPU FFTW build at LagRamses revision `632d466` and pins its executable checksum. The solver runs two static cases at 64 kpc on a uniform 256³ grid (0.25 kpc cells). Their effective namelists differ only by the QUMOND switch. Tabulated stars and gas supply the mass in both cases. A dilute static uniform gas enables the source deposition, and periodic FFTW removes its constant density mode. Cooling, star formation, enrichment, black-hole sinks, and radiation are inactive. The purpose is a first compiled field comparison of the fixed input, before testing the sensitivity to cell size and box size.

The [analysis](../../tools/ddo154_fixed_field.py) checks the compiled force arrays against the existing independent periodic discrete solver. It verifies the QUMOND source cell counts and samples midplane forces at 64 azimuths per radius. It reports Newtonian baryonic acceleration, QUMOND velocities and residuals at the ten selected SPARC radii, the 23 published Iorio radii beyond 1 kpc, and the original angular radii of those same ten SPARC velocity measurements. Each observation keeps its reported speed and uncertainty. The two radius conventions give paired sensitivity cases for the same velocities. [Radius provenance](../ddo154_littlethings_inputs_20261202/README.md#rotation-curve-radius-provenance)

The job requests four CPUs, 96 GiB, and one hour. It writes one HDF5 snapshot per case at the first step of a noncosmological run, with reported scale factor one. It uses `noutput=1`, `aout=1.1`, `tout=1.0d100`, `foutput=1`, and `fbackup=1000000000`. The estimate is 3.59 GB per snapshot based on the earlier 256³ disc run. The budget is 6 GiB each and the runner checks 64 GiB free before launch. Both effective namelist paths and the output policy are recorded in the job directory.

Local checks verified the exact namelist pair and the full force readback and rotation analysis on a synthetic HDF5 snapshot pair. The compiled DDO 154 run awaits submission.

### Grammar submission preflight

On 3 December 2026, Grammar accepted the default two-case request in partition \`normal\` through \`sbatch --test-only\` with source revision \`3b1ac179cb23ca24802e5fb060bb86bc67162dfb\`. The test identifier was absent from the scheduler after validation. The actual run awaits approval. Runtime module loading, executable and observation checksums, Python imports, and the run and log paths passed checks on Grammar. The shared filesystem had 44.92 TiB free.

We rendered both effective namelists from the pinned source and confirmed byte equality after substituting the QUMOND switch. The settings specify a uniform \(256^3\) grid in a 64 kpc periodic box, a static baryonic source and one main step. Both cases request one snapshot at scale factor 1 through periodic output, with the dummy \`aout=1.1\` and the backup clock disabled over the run. The two snapshots should total 7.17 GB. The solver will stage the effective namelists under \`/gpfs/kjhan/RAR_QUMOND/runs/ddo154_fixed_field_JOBID/{newtonian,qumond}/effective.nml\`. The Newtonian run measures the baryonic force for the comparison with the separate NFW halo prediction.

The rendered SHA-256 values are \`c8902ff85aa5a2b5f2cd0e7908204ff7156426acf27ab8e413e764cea9e3dfe2\` for the Newtonian case and \`d3a5c357639fec54b3ca3e575bde8e4b3ae79953966919de6f2bda754ea83575\` for QUMOND.

## External-field comparison

The [same runner](../../tools/ddo154_fixed_field.sbatch) accepts `--external-fields` after the full Git revision. The six cases use the same stellar and atomic gas mass source, mesh, and boundary conditions. Two cases give the Newtonian baryonic and isolated QUMOND references. Four QUMOND cases use two Newtonian environmental magnitudes in two directions. The field points along the \(x\) axis in the disc or the \(z\) axis normal to the disc. The adopted magnitudes are \(1.06\times10^{-11}\) and \(8.19\times10^{-11}\,\mathrm{cm\,s^{-2}}\), from \(\log_{10}(g_{\rm N,ext}/a_0)=-3.052\) and \(-2.166\) in the no-clustering and maximum-clustering prescriptions. The directions are sensitivity cases for the same observational magnitudes. [Environment estimates and analytic comparison](../rar_qumond_efe_reference_20261203/README.md)

For each external field, the [analysis](../../tools/ddo154_fixed_field.py) compares the compiled force with the independent periodic discrete calculation using the same Newtonian external vector. The diagnostic checks the relative \(L_2\) force difference and the coverage of the phantom-density source in the compiled run. At each observational radius, the force-equivalent speed is \(\sqrt{R\,\mathrm{median}_\phi(g_R)}\) for inward radial acceleration \(g_R\). The analysis also records the azimuthal RMS tangential force and radial variation relative to the median inward force. A nonaxisymmetric disc can have noncircular motion. The force-equivalent speeds measure the radial force response and leave orbit and gas-velocity predictions to an evolving model.

The expanded variant requests four CPUs and 96 GiB on Grammar. Use a two-hour wall-time limit for the six-case variant. Each case writes one HDF5 snapshot at the first noncosmological step, with `noutput=1`, dummy `aout=1.1`, `tout=1.0d100`, `foutput=1`, and `fbackup=1000000000`. The total planning estimate is 21.5 GB from comparable runs. The script allows 6 GiB per dump, 36 GiB total, and checks at least 64 GiB free before launch. Effective namelists are saved below `/gpfs/kjhan/RAR_QUMOND/runs/ddo154_external_fields_JOBID`.

The render-only test reproduced both previous namelists byte for byte. For each added case, the test confirmed that the sole difference from isolated QUMOND was the field vector. The shell and Python syntax checks passed. The compiled runs, force comparisons, and changes in the observed-radius residuals remain unmeasured.

## Distance and inclination sensitivity

The same readback now writes `geometry_sensitivity.csv`. It evaluates the reference distance of 4.04 Mpc and its catalogue offsets of ±0.20 Mpc with the reference inclination and its reported offsets. The SPARC velocity pairs use 64° ± 3° at both radius conventions. The Iorio curve uses 67.9° ± 1.1°. Each trial changes the geometry coherently across the rings. The two radius conventions and the two reductions are reported as separate sensitivity results. [SPARC catalogue](https://astroweb.case.edu/SPARC/SPARC_Lelli2016c.mrt) · [Iorio et al., Table 2](https://doi.org/10.1093/mnras/stw3285)

At fixed angular geometry, a distance change scales the whole model, including the gas and stellar heights and the periodic box. Surface densities stay fixed. In both Newtonian gravity and QUMOND, this leaves the accelerations unchanged at the corresponding angular radii when the external vector and acceleration scale are held fixed. The model's force-equivalent speed therefore scales as the square root of distance. The observed speed is distance-independent. For the kinematic inclination test, we rescale the rotation speed by the ratio of the sines of the reference and trial inclinations. The Iorio asymmetric-drift term stays fixed and the reference circular speed keeps its original published rounding.

For each case and ring, the table gives the radial force-equivalent speed and its offset from isolated QUMOND, the difference from the adjusted observed speed, and the change in the inferred log acceleration. The inclination trials keep the published baryonic source fixed. A change of the deprojected mass map, the gas thickness relative to the angular radii, or stellar M/L requires a new mass-source solve. No likelihood combines the reductions or treats the radius conventions as independent measurements. Earlier work also tested the external-field effect for DDO 154 and fitted its amplitude from the curve. Here the proposed field amplitudes come from the independent baryonic environment prescriptions. [Haghi et al., Sections 3–4](https://doi.org/10.1093/mnras/stw573)

A synthetic fixture verified the distance scaling, the pressure and rotation terms, and the paired radius bookkeeping. The archived catalogue and Iorio source passed their checksums. Actual geometry-dependent force residuals await the fixed-source calculations.

## Stellar normalization and H I thickness

The runner accepts `--baryon-variant ml070` or `--baryon-variant thick_hi`, with or without `--external-fields`. Each variant uses the original input photometry and annuli. The default remains the reference source. The variant tables were regenerated with the [same source converter](../../tools/ddo154_prepare_fixed_source.py) using `--stellar-ml 0.7` and `--gas-height-kpc 0.65`, respectively.

| Model | Stellar M/L | Stellar mass (solar masses) | H I exponential height (kpc) |
| --- | ---: | ---: | ---: |
| Reference | 0.5 | 2.65 × 10⁷ | 0.20 |
| `ml070` | 0.7 | 3.71 × 10⁷ | 0.20 |
| `thick_hi` | 0.5 | 2.65 × 10⁷ | 0.65 |

The higher stellar M/L is a sensitivity value. The thicker layer is motivated by a fitted height in earlier DDO 154 work. In all three cases the gas surface density, integrated gas mass including helium (3.19 × 10⁸ solar masses), radius convention, stellar height, mesh and box stay fixed. The 0.20 kpc height is smaller than the 0.25 kpc mesh spacing, so a resolution check is needed to interpret the measured thickness response. [Angus et al., Section 5.1](https://doi.org/10.1111/j.1365-2966.2012.20532.x)

Each variant recomputes the full force for the chosen set of cases. At a given radius and fixed gravity model, the difference from the reference source measures the baryonic-source sensitivity. Within each source, the difference between the environmental and isolated QUMOND forces measures the external-field response. Comparing that response across sources measures the interaction between the baryonic-source change and the external field. `analysis.json` records the physical mass-source parameters alongside the external vectors.

The regenerated reference files match the archived files byte for byte. The stellar variant preserves all radii and multiplies only the stellar surface-density column by 1.4. The thicker variant preserves both tables and changes only the second `gravity_params` entry in each effective namelist. The render-only check verified all six matched cases, snapshot clocks, and source selection. Each variant uses a fresh, variant-labelled run directory and the same job envelope as its reference variant. The six-case configuration uses four CPUs and 96 GiB. Set the wall limit to two hours at submission with `--time=02:00:00`. The six initial snapshots total an estimated 21.5 GB per job, with a 36 GiB cap and a 64 GiB free-space check. The underlying force calculations await their respective submission approvals.

After the six-case reference and at least one variant complete, the [paired analysis](../../tools/ddo154_compare_baryon_sources.py) reads their compact products and writes a new CSV. For example, use `python ddo154_compare_baryon_sources.py REF matched.csv --ml070 ML070 --thick-hi THICK_HI` with the corresponding run directories. The tool verifies the product hashes, compares the recorded executable checksum, and requires the same mesh, box, external vectors, observation IDs, radii, and velocities. The Iorio and SPARC reductions and the paired radius conventions keep their own rows.

The CSV gives the acceleration residual relative to the observed speed and the change in the Newtonian baryonic acceleration at each radius. For each external field it also gives the acceleration offset from isolated QUMOND, in dex, for both sources. Subtracting the reference offset from the variant offset measures how that single mass-source change alters the external-field response. These are radial force diagnostics. The in-plane cases still require a gas-kinematic model to predict the measured rotation. Synthetic inputs recovered both an imposed zero interaction and a nonzero interaction. The test also verified rejection of a different mesh spacing, a modified input file, and an attempt to overwrite the result.

## Mesh and periodic-box sensitivity

The [same runner](../../tools/ddo154_fixed_field.sbatch) accepts the following grid options with the reference source or either baryon variant. Comparing the two 64 kpc runs isolates a change in cell width. Comparing the two fine runs at 0.125 kpc isolates a change in periodic box size at that cell width. Two resolutions measure sensitivity over this interval. The measured response still requires a higher-resolution check if the fine and coarse results differ appreciably at the radii used to assess the external field.

| Option | Box (kpc) | Mesh | Cell width (kpc) | Estimate per HDF5 dump | Six-case estimate |
| --- | ---: | ---: | ---: | ---: | ---: |
| Default | 64 | 256³ | 0.250 | 3.59 GB | 21.5 GB |
| `--grid 64kpc512` | 64 | 512³ | 0.125 | 28.68 GB | 172.1 GB |
| `--grid 32kpc256` | 32 | 256³ | 0.125 | 3.59 GB | 21.5 GB |

The smaller box changes code units while preserving the physical stellar and gas radii, scale heights, surface densities, total masses, and external acceleration vector. The source and radius conventions stay fixed. In the 32 kpc run the staged original tables are retained under `original_box_source/`. The profile in the field solve continues to use the analytic vertical cell average. The 512³ option uses the tested uniform-grid capacity of 25.6 million octs and retains CPU FFTW and full-cell source diagnostics. [512³ reference namelists](../rar_ngc2403_fr02_recovery_20261108/gate512/qumond/effective.nml)

The 512³ check uses four CPUs and an initial 192 GiB memory allocation. For six cases, submit with `--mem=192G --time=04:00:00` when approved. The runner checks 256 GiB of available space and caps each snapshot at 36 GiB, or 216 GiB for six. The 512³ size estimate comes from the archived two compiled snapshots in Syntax job 451793. The measured runtime and peak memory of those GPU solves do not establish the CPU cost of the new configuration. Each run retains one initial noncosmological dump per case and records the effective namelist path and clocks. [Archived snapshot measurements](../../rar_ngc2403_512_analysis_recovery_2026-11-08.md)

The original case namelists match byte for byte. Render checks covered both alternative grids with all three sources, checked the external vectors and clocks, and recovered identical physical profiles in both box sizes. Synthetic readback verified the recorded box, cell width, and phantom-source cell counts and rejected inconsistent snapshot meshes. Slurm runs and the resulting changes in the force remain unmeasured.

The [grid comparison](../../tools/ddo154_compare_grids.py) reads compact outputs from the three completed grids in the order 64 kpc at 256³, 64 kpc at 512³, and 32 kpc at 256³. The script verifies the physical source profiles, solver identity, applied external field and observational sampling. It reports signed speed and acceleration changes per ring and the change in the selected SPARC curvature at 1.97, 3.95, and 5.92 kpc. Dividing absolute speed changes by marginal velocity errors gives a scale for the numerical sensitivity. The comparison still requires the three field runs.

## NFW radial holdout

The [holdout tool](../../tools/ddo154_nfw_radial_holdout.py) reads the checksum-verified compact products of a completed two-case or six-case job. It adds an analytic spherical NFW halo to the native Newtonian baryon force of that job. The search covers 8–140 km/s in V200c and 2–40 in c200c, using H0 of 67.36 km/s/Mpc. Fits at a search boundary are flagged. This is a fixed-source halo comparison at nominal observational geometry. An independently constrained halo and its hydrodynamic evolution remain part of the cosmological comparison.

The primary Iorio curve and each SPARC radius convention are scored separately in three contiguous radial blocks. For each block the tool fits V200c and c200c on the other two, with the reported diagonal velocity errors. Only the held-out radii contribute to its reported predictions. The QUMOND curves use the same observed points and their previously specified force solutions. The in-plane forcing cases report radial force-equivalent speeds, with noncircular streaming left for a gas-kinematic model. Shared observations, overlapping training sets, and omitted radial covariance limit the interpretation of the scores.

Use `python ddo154_nfw_radial_holdout.py RUN NEW_OUTPUT` on Grammar after the force job completes. The script writes the per-radius speeds and RAR residuals in `heldout.csv` and the fold scores, halo parameters, fit edges, and input hashes in `summary.json`. This step reads no force snapshots and writes none. Synthetic two- and six-case products recovered the imposed NFW parameters throughout the folds. Changing one held-out block left its own training fit unchanged, and a modified input failed the checksum check. Fit parameters and scores for actual DDO 154 await the force run.

### Local feature holdout

Add `--feature` to this command to score the triplet selected by the [SPARC baryonic-feature screen](../sparc_baryon_feature_screen_20261203/README.md). The feature test uses the nominal SPARC radii 1.97, 3.95, and 5.92 kpc and the original 120″, 240″, and 360″ radii. It measures the Iorio pressure-corrected speeds at those three original angular rings. At 4.04 Mpc they correspond to 2.350, 4.701, and 7.051 kpc.

A single NFW fit uses the Iorio points outside 1.970–7.051 kpc, excluding the full feature interval of both radius conventions. Five native Iorio points remain, with three on the inner side and two on the outer side. The same halo predicts all three triplets. This avoids stitching different radial-fold fits across a feature. The report records the training radii, fitted halo parameters, grid-edge flag, three speeds per model, signed log-acceleration contrasts, and each model's contrast residual. For the observation it propagates the three diagonal speed errors. The triplets and reductions retain correlated errors, and the small training set limits the NFW constraint. The gas and rotation profiles from Iorio share a data cube. Significance and model ranking would need a joint covariance model and additional galaxies.

Synthetic products at the actual observed radii recovered an injected 0.04 dex QUMOND–NFW contrast for both the two- and six-case paths. Modifying the central observed speeds changed their contrast and left the outer NFW fit unchanged. The check also covered an older two-case archive without the paired angular radii when using the original command. Measured feature contrasts require the compiled DDO 154 force outputs.

Use `--compare-reductions` to add the published SPARC, Iorio, and THINGS comparisons. This option includes the feature holdout, applies its one Iorio-trained halo, and evaluates one set of force predictions per radius convention. Each of the three reductions is scored at those same radii using its own measured speeds and ringwise error box. For a model contrast $C_m$ and observational box $[C_{\min}, C_{\max}]$, the reported residual box is $[C_m-C_{\max}, C_m-C_{\min}]$. These are sensitivity bounds with no joint confidence level. THINGS and Iorio share VLA observations, and the two SPARC entries use the same velocities. [Archived observational contrasts](../ddo154_feature_uncertainty_20261203/README.md) · [Published THINGS recovery](../ddo154_things_feature_20261203/README.md)

The post-processing checks the run's three velocity-input checksums against the archived source identities. It checks the force and observed radii and verifies the directly matched velocities. The same command consumes the compact products of either the two-case or six-case job.

```sh
python provenance/tools/ddo154_nfw_radial_holdout.py RUN NEW_OUTPUT --compare-reductions
```

The [photometry-based halo reference](../ddo154_photometric_halo_20261203/README.md) adds a separate NFW prediction whose parameters depend on the stellar photometry and population relations. Its archive includes the preliminary calculation with the SPARC baryonic accelerations and the command for applying the same reference to the compiled forces.

### Snapshot-free grid and thickness comparison

The [Grammar job](../../tools/ddo154_reference_grid.sbatch) uses a
[reflection-symmetric periodic reference](../../tools/ddo154_reference_grid.py).
The comparison holds stellar M/L at 0.5 and changes only the vertical
gas scale height from 0.20 to 0.65 kpc at each grid setting. The
64 kpc box uses 256, 512 and 1024 cells per side. The 128 kpc box
uses 1024 cells per side to retain the 0.125 kpc pitch of the middle
grid. All eight solves sample the same two radius conventions. No
observed speed enters the comparison.

The output fields.json records sampled masses and both speed curves.
The 288 rows in gaps.csv compare QUMOND with Newtonian baryons plus
each of 18 photometry-based NFW profiles. Both anchors select only the
halo and leave the prescribed stellar disc unchanged. Each gap is
QUMOND minus halo in log acceleration curvature, in dex. The 36 rows
in changes.csv hold the triplet and halo fixed. Coarse and fine shifts
subtract the preceding grid result. Box shifts subtract the 64 kpc
result at fixed pitch. The thickness differences subtract the thin
disc result. The extrema span tested choices, without a statistical
interpretation or a continuum error estimate.

The synthetic disc test compares both periodic volumes with direct
full-grid FFT solutions. A mock calculation checks the pairing of
the two thicknesses and four grids using the archived halo parameters.
The compiled field comparison remains separate. No DDO 154 force
measurement is implied by the tests.

### Can the radius assignment reverse the model ranking?

The [paired comparison](../../tools/ddo154_radius_pair.py) follows the
force solves without changing the density, fitting velocities or
selecting radii. It compares 144 fixed combinations of thickness, mesh,
box and halo parameters. In radius_pairs.json a positive advantage
means a smaller absolute curvature residual for QUMOND. The advantage
is monotonic in the observed contrast for fixed predictions. Evaluating
the two extrema of each archived speed error box gives the full range
for each reduction separately.

Both SPARC entries reuse the same three velocity measurements. For a
joint check write x = log10(V) and C = 2 w x, where w subtracts the
endpoint interpolation in log radius from the middle value. The term
in log radius cancels. For predicted contrasts Q and N the signed
distance sign(Q − N) [C − (Q + N)/2] is positive when QUMOND is closer.
Reverse the sign to test an NFW preference. For each pair of choices,
maximize the smaller signed distance over a single box in x. The
objective is affine on each side of the equal-distance plane. Checking
the original vertices and intersections of the plane with box edges
therefore suffices. The output retains a maximizing speed vector.

The first letter denotes catalogue radii and the second denotes original
angular radii. Q_N or N_Q with a maximum above 1e-10 dex permits a
reversal at identical speeds. A feasible pattern need not be unique.
Near ties in the predictions are flagged separately. The tolerance is
numerical. The boxes have no joint coverage probability. Iorio and
THINGS use interpolation at different native positions, so only their
separate marginal comparisons are reported. The joint test has been
checked against linear programming for fabricated predictions. Actual
DDO 154 model rankings await the periodic reference calculations.
