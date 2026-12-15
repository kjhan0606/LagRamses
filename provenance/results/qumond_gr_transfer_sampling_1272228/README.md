# Baryon-only GR transfers for the QUMOND zoom comparison

Grammar job `1272226` generated the 102,400-sample CAMB table and completed on 7 November 2026 in 27 h 54 min. Comparison job `1272228` finished in 4 s. Both jobs exited with code `0:0`. The original generation and comparison manifests passed on 2 December 2026. The 199 MB transfer table remains under `/gpfs/kjhan/RAR_QUMOND/analysis/q_camb_full_l10_k102400_1272226/`. The original comparison is under `/gpfs/kjhan/RAR_QUMOND/analysis/q_camb_k102400_compare_1272228/`.

## Parent-grid sampling result

The two tables differ in `k_per_logint` (51,200 versus 102,400). They use the same CAMB 1.6.5 accuracy settings, matter inventory (baryons and no CDM), starting redshift 49, and maximum wavenumber. The comparison uses signed linear interpolation in log wavenumber and weights by the number of modes on the periodic `256³` grid in a 25 Mpc/h box. The limits were 1% RMS difference relative to the denser table and 0.1% sign disagreement after excluding reference amplitudes below 1% of the band RMS.

| Wavenumber (h/Mpc) | Density RMS difference | Velocity RMS difference | Density sign disagreement | Velocity sign disagreement |
|---:|---:|---:|---:|---:|
| 4–8 | 0.481% | 0.484% | 0.000% | 0.000% |
| 8–16 | 0.939% | 0.945% | 0.005% | 0.016% |
| 16–32 | 1.903% | 1.914% | 0.332% | 0.341% |
| 32–56 | 3.385% | 3.412% | 0.808% | 0.775% |

Both fields met the limits in each band below 16 h/Mpc and failed them in the last two bands. The denser table serves as the comparison reference. Its convergence, the numerical accuracy of the realized GRAFIC fields and the validity of the GR perturbation prescription under QUMOND remain open. The [original result](summary.json) includes the CAMB settings, mode counts and all bands.

### Differences at identical CAMB output nodes

The two archived runs used the same patched CAMB 1.6.5 library, with matching `camblib.so` SHA-256 `80f1c00e1eec8a7ece819b762a2c4a5d7fd70b385bd4397d93b15088d3de7ee0`. Of the 302,252 rows in the 51,200-sample table, 301,396 have exactly the same reported `k/h` as rows of the 102,400-sample table. We compared the signed transfer values directly on those rows. We also evaluated both tables on the parent Fourier lattice using natural cubic splines in log wavenumber, matching LagMUSIC's signed interpolation rule. To isolate the impact of point spacing, we sampled the dense spline at the coarser table's wavenumbers and splined those samples back to the same lattice. [Reproducible analysis](compare_table_nodes.py) · [Results and input hashes](table_node_comparison.json)

| Wavenumber (h/Mpc) | Identical table nodes, density / velocity | Parent modes, two cubic splines | Parent modes, dense solution on both grids |
|---:|---:|---:|---:|
| 8–16 | 0.851% / 0.856% | 0.932% / 0.937% | 0.017% / 0.017% |
| 16–32 | 1.684% / 1.694% | 1.830% / 1.842% | 0.033% / 0.033% |
| 32–56 | 3.239% / 3.261% | 3.087% / 3.111% | 0.061% / 0.061% |
| 56–100 | 5.815% / 5.840% | — | — |
| 100–118 | 9.902% / 9.989% | — | — |

The entries are RMS differences divided by the RMS of the denser reference. The table-node comparison weights each reported node equally. The Fourier-lattice comparisons weight each distinct wavenumber by its mode multiplicity. The 32–56 h/Mpc parent band also has 0.759% density and 0.849% velocity sign disagreement under cubic interpolation, with the prior near-zero cut. The sign and RMS criteria still fail in both parent bands above 16 h/Mpc. The table-node differences show that the discrepancy arises primarily in the CAMB outputs before LagMUSIC interpolation. The dense solution used to isolate interpolation serves as a numerical control, with its own physical and numerical accuracy still open.

CAMB's `InitVars` in `fortran/cmbmain.f90` sets the early time for the shared thermal-history calculation with `GetTauStart(maxq)`, and `maxq` can be set by `Transfer%kmax * exp(1 / Transfer%k_per_logint)`. Consequently, changing the requested sampling at fixed `kmax` can also change the history used to evolve the same Fourier mode. To test this mechanism, set `kmax = Q * exp(-1 / k_per_logint)` for both sampling settings, with a common `Q` chosen so this branch determines `maxq`. Compare shared nodes for fixed and variable `maxq` at the same perturbation integration tolerance, then vary that tolerance independently. The first comparison can use the existing parent-grid band before an expensive extension beyond `600.53 Mpc^-1` for level 12. No fixed-history CAMB rerun or realized initial-condition fields are included in this audit.

### Thermal-history comparison prepared for Grammar

The [CAMB probe](../../tools/qumond_camb_thermo_probe.py) uses the archived CAMB 1.6.5 library and the same baryon-only GR cosmology as the original runs. It calculates at redshifts 49 and 0 and retains the redshift-49 baryon density and Newtonian velocity transfers. The nominal upper wavenumber is 40 Mpc⁻¹, enough to cover the 37.53 Mpc⁻¹ parent corner. At the previous cutoff of 80 Mpc⁻¹, the archived 1600 and 3200 tables differ by 10.79% in density and 10.85% in velocity across 1,109 identical nodes at 16–32 h/Mpc. Across 887 identical nodes at 32 h/Mpc to the parent corner the differences reach 21.02% and 21.17%. These RMS differences motivate the choice of two smaller samplings for the diagnostic. The magnitude of the offset at the new cutoff remains to be measured.

| Case | `k_per_logint` | `Transfer.kmax` (Mpc⁻¹) | `InitVars` upper scale (Mpc⁻¹) | `IntTolBoost` |
|---|---:|---:|---:|---:|
| Coarse | 1600 | 40.000000 | 40.025008 | 1.0 |
| Fine | 3200 | 40.000000 | 40.012502 | 1.0 |
| Coarse, fixed start | 1600 | 39.987502 | 40.012502 | 1.0 |
| Coarse, fixed start and tighter integration | 1600 | 39.987502 | 40.012502 | 1.2 |

The probe checks that the intended `InitVars` branch supplies the upper scale. It compares the electron fraction, opacity, baryon temperature and sound speed squared at 2,048 common conformal times. It also compares transfers at native, double-precision shared wavenumbers in the two parent bands from 16 h/Mpc to the corner, with no interpolation. The transfer statistics use equal weights per shared node. The separate comparisons measure the effects of changing the upper scale at fixed sampling, changing sampling at fixed upper scale, and tightening the scalar ODE tolerance at fixed sampling and upper scale. `Thermo_Init` in `fortran/results.f90` uses the initial conformal time to set both the number and spacing of its thermal-history samples. Similar sampled histories and a reduced transfer discrepancy in the fixed-start comparison would support this mechanism. These tests address neither absolute perturbation accuracy nor the missing level-12 Fourier band.

The [Grammar job](../../tools/qumond_camb_thermo_probe.sbatch) requests four CPUs, 8 GiB and up to four hours. The archived 1600 and 3200 runs at the larger cutoff of 80 Mpc⁻¹ took 26:31 and 52:25, respectively, at four CPUs. The new job runs four cases in fresh directories, estimates less than 25 MB of output, checks for 2 GiB of free disk space, and writes zero GRAFIC sets and zero RAMSES snapshots. The library hash, actual Python bindings, settings, and shell syntax were checked. A synthetic four-case check recovered the imposed transfer and thermal differences and rejected a mismatched wavenumber grid. The relevant scientific calculations await submission approval.

### Level-12 transfer diagnostic

The same runner's `zoom` profile extends the diagnostic through the level-12 corner of the 25 Mpc/h box, at 891.519 h/Mpc or 600.527 Mpc⁻¹. It uses the archived baryon-only cosmology and nominal cutoff 640 Mpc⁻¹. All three cases set the same `InitVars` upper scale, \(640\exp(1/512)\,\mathrm{Mpc}^{-1}\). The 256-sample coarse case requests \(640\exp(-1/512)\,\mathrm{Mpc}^{-1}\). The two 512-sample fine cases use `IntTolBoost` of 1 and 1.2, so their nominal scalar tolerance differs by \(e^{-1}\) at `AccuracyBoost=5`. The solver must return a finite, increasing table that spans the box fundamental through the L12 corner.

The comparison reports separate density and velocity RMS and sign differences in six bands from 16 h/Mpc to the L12 corner. The sampled cases are compared at matching native double-precision wavenumbers. A natural cubic spline in log wavenumber fitted to the shared nodes of the fine solution also predicts the omitted fine nodes. This measures the error of thinning one fixed solver output without mixing it with a change of the ODE solution. Equal weighting applies to nodes within each band. The chosen spacings diagnose high-wavenumber sensitivity. Final interpolation into LagMUSIC, convergence of denser tables, and the realized fields require their own tests.

Synthetic arrays verified both profiles, the recovery of independent transfer and tolerance offsets, the interpolation of held-out nodes, and rejection of mismatched wavenumbers. The `zoom` profile requests four CPUs and 8 GiB. Its three sequential cases have a proposed 12-hour Slurm wall limit pending a measured high-wavenumber run time. Output is expected below 25 MB and includes zero GRAFIC sets and zero RAMSES snapshots. Both profiles await their respective submission approvals.

## Implications for Group 434

- The historical gas-only QUMOND level-8/9 diagnostic (`1269585`) used an exploratory region derived from a different z=4 ΛCDM member trace. Its transfer file is byte-identical to the sparse GR table used in the historical uniform pair (`1260246`). The Group 434 ΛCDM zoom (`1594575`) has a separate target trace and reaches level 12. A [direct byte comparison](#common-parent-white-noise) now establishes that both zooms and the uniform pair share their entire level-8 white noise after registration.
- The 102,400-sample table ends at 118.77 h/Mpc. The comparison checked modes through 55.72 h/Mpc, the level-8 grid corner. The [code trace below](#lagmusic-fourier-band-and-extrapolation) establishes which finer grids exceed the tabulated range.
- A fixed high-resolution region from the Group 434 trace could test QUMOND within that selected initial patch. A comparison of galaxies formed in both models requires tracing each galaxy to its own initial region and checking the achieved resolution. For cosmological QUMOND, the starting density and velocity, background and physical acceleration scale must be specified consistently. The selected baryon-only Λ-like background with GR transfers remains a conditional model.

The [Group 434 initialization result](../lcdm_g434_density_reader_1595548/README.md) supports a short ΛCDM initialization step. The [Astra review](../astra_topjournal_review_20261202/README.md) describes the separate test of rotation-curve features in observed galaxies using prescribed baryon fields. That test can proceed independently of the cosmological transfer prescription.

## Common parent white noise

The compact `wnoise_0008.bin` files contain a 12-byte dimension header followed by `256³` doubles. The LagMUSIC cache writer stores the values in x-major order with z varying fastest, starting at unshifted index `−shift` on each axis. The [verification script](verify_parent_noise.py) checks each file's archived checksum, reverses the logged cyclic shift by reindexing the bytes, and hashes the registered file. It does not regenerate perturbations.

| Archived case | Logged shift in level-8 cells (x, y, z) | Matches uniform ΛCDM noise after registration |
|---|---:|---|
| Uniform ΛCDM and QUMOND `1260246` | (0, 0, 0) | Both match |
| QUMOND diagnostic zoom `1269585` | (119, −82, −117) | Yes |
| Group 434 ΛCDM zoom `1594575` | (−50, 119, 10) | Yes |

The registered SHA-256 is identical for all four files. This verifies the parent realization across models and permits reuse of the unshifted parent noise for future paired initial conditions. The initial density and velocity still depend on the model's transfer functions and normalization. The two zooms refine different regions: the log's unshifted ellipsoid x bounds are `0.6414–0.7524` for Group 434 and `0.9296–1.1383` for the QUMOND diagnostic, with the latter interval wrapping at the box boundary. These bounds are disjoint even with wrapping. A matched high-resolution comparison still needs a common, explicitly chosen focus and separate fine-noise verification. [File and checksum results](parent_noise_hashes.json)

## LagMUSIC Fourier band and extrapolation

The `1594575` executable matches SHA-256 `687220cdb68d6ee9fafd4da3a23b1ef751dcb10d3ce621a183ee1fd66f9fe415`. Its source is LagMUSIC `4b81ae9e4ba550d4fa230b62445b3613bb157147` with the signed-interpolation diff `da584d34ead98bb201714629b46456eac9e27e5d1dc83b9a6848a66374bdbc23` (SHA-256). The effective configuration sets `kspace_TF=yes`. The run log shows level-12 convolutions for both baryon density and baryon velocity on a padded `1272³` grid.

`GenerateDensityHierarchy` in `src/densities.cc` builds a doubled spatial patch at each refined level for the Fourier convolution. `kernel_k::fetch_kernel` in `src/convolution_kernel.cc` doubles the patch length along with the mesh size. The cell spacing remains the parent box length divided by `2^level`. For these cubic patches, the convolution evaluates the transfer for every FFT mode magnitude through the corner, including Nyquist modes in all three directions. The class member `kmax_` records the axial Nyquist value. `at_k` passes the full mode magnitude to `TransferFunction_k::compute` without using that member as a cutoff. The limits of the tabulated spectrum diagnostic and the normalization integral likewise do not constrain the Fourier convolution.

| Level | Axial Nyquist (h/Mpc) | FFT corner (h/Mpc) | FFT corner (1/Mpc, h = 0.6736) |
|---:|---:|---:|---:|
| 8 | 32.17 | 55.72 | 37.53 |
| 9 | 64.34 | 111.44 | 75.07 |
| 10 | 128.68 | 222.88 | 150.13 |
| 11 | 257.36 | 445.76 | 300.26 |
| 12 | 514.72 | 891.52 | 600.53 |

`transfer_CAMB_plugin::compute` in `src/plugins/transfer_camb.cc` extrapolates above the last row. For columns with any nonpositive value, including the signed baryon density and velocity entries in the 102,400-sample table, the rule extends each transfer linearly in `log10(k)` using the last two rows. For strictly positive columns it extends `log10(T)` in `log10(k)`. Evaluating the signed rule with the 102,400-sample table gives a density transfer of `−1.223e−4` and a velocity transfer of `−1.007e−4` at the level-12 corner, from `−2.015e−9` and `−1.651e−9` in the last tabulated row. These are values of the extrapolation formula, with the table's column normalization, before multiplying by the primordial spectrum factor. They are neither independent CAMB calculations nor measured IC errors.

The Group 434 ΛCDM transfer covers the full Fourier band with its last row at `1525.20 h/Mpc`. The historical level-9 QUMOND trial also covered its evaluated band with a last row at `155.88 h/Mpc`; it used the numerically sensitive sparse table discussed above. The denser QUMOND candidate table under review spans level 9, and each of levels 10–12 would request modes above its last row. Use the upper frequency of the actual consumer as the coverage check for any future table, as the existing [ΛCDM preparation](../../tools/lcdm_photometric_zoom_l12_inputs.py) already does. For this level-12 configuration, coverage requires a final tabulated value at or beyond `891.52 h/Mpc` (approximately `600.53 Mpc^-1`, using the unrounded bound). Sampling and realized-field tests are separate from coverage.

LagMUSIC commit [`a244269`](https://github.com/kjhan0606/lagMUSIC/commit/a244269a08c645be0bab099758919bbe98910840) adds `require_transfer_k_coverage = yes` under `[setup]` for `camb_file` with `kspace_TF = yes`. It compares the raw table endpoints with the fundamental and corner modes of each convolution grid, including the doubled extents of refined patches. Failure reports the first uncovered level and exits with status 1 before generating white noise. The option applies to nonzero modes in the density and velocity convolutions. Normalization and diagnostic spectra keep their existing integration and interpolation behavior.

The MPI/OpenMP build passed synthetic input checks with one rank. A short upper endpoint failed at the finest grid, and a short lower endpoint failed at the periodic base. A table with sufficient coverage passed the check. The same short table reached output setup with the option omitted. Real-space sampling and the analytic plug-in yielded explicit input errors with the option enabled. The fixtures stopped before white-noise generation. Production use requires enabling the option in the new IC configuration.

### Parallel interpolation

The historical CAMB plugin allocates one GSL interpolation accelerator per field and shares it across Fourier-convolution OpenMP threads. GSL's accelerator updates its cached interval and access counters during evaluation. The four-thread `1594575` run reaches this path even with a single MPI rank.

LagMUSIC commit [`2da3622`](https://github.com/kjhan0606/lagMUSIC/commit/2da3622cdcfd5840b40bb9b05ef67f1ccffb566f) gives each thread its own accelerator and resets the cached interval before use with a table too small for that interval. It retains the signed and positive spline evaluation rules and file-boundary behavior. The preceding commit in that branch captures the signed-interpolation patch used in the historical build.

The linked CAMB plugin passed `tests/test_camb_thread_replay.cc` against GSL 2.8 using GCC 13.2 and OpenMP. For 49,116 evaluations of six density and velocity fields in two synthetic 13-column tables, the four-thread result matched the one-thread result bit for bit. Instrumentation counted zero shared accelerator addresses across thread pairs. The historical code returned the same values in this fixture but shared addresses in all 72 cache/thread-pair checks, causing the regression test to fail. The corrected plugin also compiled with the production MPI and OpenMP flags using `mpiicpx`.

This software test measures cache isolation and spline evaluation only. The full Fourier convolution, GRAFIC fields, and the impact on archived runs remain unmeasured.

### Primordial amplitude and velocity normalization

The archived paired uniform-grid test, Grammar job 1260246, used the same seed and CAMB primordial parameters at redshift 49. LagMUSIC's default normalization recovered its global coefficient from each model's CAMB \(\sigma_8(z=0)\) and its own growth factor. This introduces a constant power offset at fixed transfer shape.

For \(k_h=k/h\) in \(h\,\mathrm{Mpc}^{-1}\), the CAMB column is \(\widetilde T_b=T_b/k^2\) with \(k\) in \(\mathrm{Mpc}^{-1}\). Combining this column with the primordial curvature power gives the density power in \((\mathrm{Mpc}/h)^3\).

\[
P_{\delta_b}(k_h)=2\pi^2 A_s h^4(h/k_\star)^{n_s-1}
k_h^{n_s}\widetilde T_b^2 .
\]

LagMUSIC prints its input diagnostic as \(\mathrm{pnorm}\ k_h^{n_s}\widetilde T_b^2\), smaller than that Fourier convention by \((2\pi)^3\). The corresponding setting is \(\mathrm{pnorm}=A_s h^4(h/k_\star)^{n_s-1}/(4\pi)=3.141142378358898\times10^{-11}\) in both branches for \(A_s=2.1\times10^{-9}\), \(k_\star=0.05\,\mathrm{Mpc}^{-1}\), \(h=0.6736\), and \(n_s=0.965\). The input velocity column is the CAMB Newtonian velocity transfer normalized by \(-k/(aH)\), with the same \(k^{-2}\) storage factor. Converting the corresponding velocity power multiplies the input diagnostic by \((2\pi)^3(a_i H_{\rm CAMB}/[h k_h])^2\). LagMUSIC applies the inverse \(k_h\) in the velocity generator. The remaining factor to configure is \(a_i H_{\rm CAMB}/h\), including photons and massless neutrinos in the reference expansion.

| GR transfer branch | Archived density power / common-\(A_s\) density power | Archived velocity power / common-\(A_s\) velocity power | Target velocity factor, \((\mathrm{km/s})/(\mathrm{Mpc}/h)\) | Candidate velocity multiplier |
|---|---:|---:|---:|---:|
| \(\Lambda\)CDM | 0.98126 | 0.96709 | 399.75977 | 1.00730074 |
| Baryon-only QUMOND prescription | 0.89891 | 0.82192 | 164.19436 | 1.04579206 |

The [normalization audit](audit_primordial_normalization.py) verified the six input hashes and reconstructed the printed density and velocity diagnostics with a relative \(L_2\) error below \(1.7\times10^{-6}\) across 300 wavenumbers in each branch. The [recorded ratios](primordial_normalization.json) measure constant power offsets for fixed transfer tables and the archived uniform configurations. A future same-\(A_s\) preview can use `force_pnorm` and `vfact_scale` under LagMUSIC's `[setup]` section. The velocity multiplier depends on the unscaled velocity factor of the exact run configuration and requires verification on generated fields. The archived \(\Lambda\)CDM parent lineage keeps its original normalization.

### Density-gauge sensitivity on the parent grid

The CAMB table pairs a synchronous baryon density with a Newtonian-gauge velocity. With the synchronous-frame shear \(\sigma\), the shift to the zero-shear frame is \(-\sigma\). For nonrelativistic baryon rest mass, the density shift is \(-3\mathcal H\sigma/k\). The CAMB CDM-velocity column stores \(-k\sigma/\mathcal H\), using the same \(k^{-2}\) storage factor as the density column. Thus the Newtonian-gauge density transfer equals the synchronous transfer plus \(3(\mathcal H/k)^2\) times the stored CDM-velocity column. This column encodes the coordinate shift also in the archived zero-CDM GR calculation. The native columns reproduce the signed baryon–CDM relative-velocity identity to a relative \(L_2\) residual below \(2.3\times10^{-7}\), scaled by the CDM-velocity column. [CAMB transfer conventions](https://camb.info/readme.html) · [CAMB 1.6.5 source](https://github.com/cmbant/CAMB/blob/1.6.5/fortran/equations.f90) · [CAMB frame transformations](https://github.com/cmbant/CAMB/blob/master/camb/symbolic.py)

| CAMB table | RMS gauge shift / synchronous RMS, all parent modes | Largest RMS ratio in the tabulated bands | Change in total density variance |
|---|---:|---:|---:|
| Archived \(\Lambda\)CDM | \(1.27\times10^{-5}\) | \(7.07\times10^{-5}\), below 0.5 \(h\,\mathrm{Mpc}^{-1}\) | \(+6.03\times10^{-6}\) |
| Archived baryon-only GR | \(1.60\times10^{-5}\) | \(1.33\times10^{-4}\), 2–8 \(h\,\mathrm{Mpc}^{-1}\) | \(+3.19\times10^{-5}\) |
| Dense 102,400-sample baryon-only GR | \(1.60\times10^{-5}\) | \(5.53\times10^{-4}\), 2–8 \(h\,\mathrm{Mpc}^{-1}\) | \(+3.20\times10^{-5}\) |

The audit used every nonzero mode on the \(256^3\), \(25\,h^{-1}\,\mathrm{Mpc}\) periodic parent mesh and weighted variances by the mode multiplicity and the primordial factor \(k_h^{n_s}\). The largest band change in density variance is \(3.59\times10^{-4}\) in magnitude on the dense table. The result measures the two GR density conventions in this box at \(z=49\). It leaves relativistic MOND perturbations and the level-12 transfer band open. [Reproducible audit](audit_primordial_normalization.py) · [Band results and input hashes](primordial_normalization.json)

### Group 434 field replay

The [Grammar job script](../../tools/lcdm_g434_music_replay.sbatch) prepares three realizations on one node at redshift 49 and levels 8–12. It uses the archived executable at four threads and a build pinned to `2da3622` at one and four threads. Each case reads the same byte-verified copies of the five archived white-noise arrays via MUSIC's restart path. The original input directory is read-only to this workflow. Checksums pin the effective configuration, target points, transfer table, historical executable, and reference GRAFIC fields.

The [field comparison](../../tools/lcdm_g434_music_replay.py) checks header and refinement-mask agreement, then measures the density, velocity, CDM displacement, and passive-scalar differences across each raw grid and in its marked cells. It records changes in the `delta_b <= -1` counts. The archived versus replayed historical build measures repeatability. The two four-thread builds compare the implementation on the same node. The two corrected runs measure residual thread-count dependence. The differences remain at the GRAFIC array level, prior to any RAMSES density correction or AMR evolution.

The allocation requests one CPU task, four CPUs, 128 GiB, and at most four hours. The three GRAFIC sets and one private copy of the white noise require about 43 GB, estimated from the archived sizes. The job checks for 128 GiB of free space, uses a new job-ID directory, and allows 96 GiB for its products. The workflow requests zero RAMSES snapshots. Shell syntax, the archived header and file-size assumptions, and the comparison logic on synthetic fixtures passed local checks. The field replay is prepared for submission and has no new measured IC result.

### Common primordial amplitude replay

The prepared replay reads the same two GR CAMB tables as job 1260246 at redshift 49 and targets one primordial normalization, `force_pnorm = 3.141142378358898e-11`. The two branches use their own velocity conversion from the archived audit. For the same transfer shape, the expected displacement and density amplitude ratio is the square root of the new-to-old normalization ratio. The velocity amplitude ratio includes the additional branch-specific velocity multiplier. The replay compares all 20 signed GRAFIC fields cell by cell, verifies the original extended headers and white-noise files, and tests gas-density positivity. The comparison applies to the archived uniform, linear 1LPT realization without a local Lagrangian density approximation. The calculation does not change the density gauge, transfer shapes, or the matter inventories in the archived tables.

The [Grammar job script](../../tools/qumond_primordial_ic_replay.sbatch) pins the original LagMUSIC executable and configuration and uses private copies of the same white noise with one thread. The request is one CPU, 8 GiB of memory and 30 minutes. The expected output comprises 20 GRAFIC fields totaling about 1.35 GB, two roughly 128 MiB white-noise copies, and compact logs. No RAMSES outputs are written. The scaled results will test the GR-based initialization prescription. An evolved zoom still requires the matched fine-grid transfer and its own reader and force comparisons. [Signed field audit](../../tools/qumond_primordial_ic_replay.py)

### Signed spectra of the realized parent fields

Run [qumond_parent_spectra.sbatch](../../tools/qumond_parent_spectra.sbatch)
with a full revision. The job reads the two archived density cubes and
six baryonic velocity components from 1260246. Verify both transfer tables,
the field hashes and the shared noise first. The job requests one CPU,
8 GiB and 15 minutes. Reserve 16 MiB free for small tables and logs.
No new MUSIC realization, IC file, RAMSES snapshot or backup is written.

The [estimator](../../tools/qumond_parent_spectra.py) rescales each branch
in memory by the positive square root of the target to archived power
normalization ratio. Peculiar velocities also receive the archived
branch-specific vfact_scale. Form theta = -i k dot v / (a H/h) for k
in h/Mpc. Positive theta denotes convergence. Divide each forward FFT
by the cell count. Multiply shell averages of real Fourier products by
the comoving box volume, using conjugate multiplicities. Drop DC and all
Nyquist planes. P_delta, P_theta and P_delta_theta have units (Mpc/h)^3.
P_velocity_longitudinal adds (km/s)^2 and uses the mode-specific factor
(a H/h / k)^2 before binning. No transverse power enters the estimate.

Compare delta times the signed velocity transfer with theta times the
signed density transfer within each branch. Compare each branch's
realized field times the other branch's corresponding transfer across
branches. The first field in each comparison is the numerator of the RMS
ratio. Normalize residuals by the second RMS. The products avoid division
at individual transfer nodes. The check assumes identical phase and
spatial filtering for each compared field. Common filtering errors can
cancel. The density and velocity conventions remain the archived mixed
GR gauges. Report every band separately, including the unresolved
high-k bands. A common primordial amplitude does not equalize baryonic
initial perturbations or expansion histories. Only a separate force-law
control at fixed gas fields and background can isolate gravity.

### Absolute replay against shared white noise

The updated parent spectra job also writes noise_replay.json. The
[replay](../../tools/qumond_noise_replay.py) targets the unscaled files
from 1260246, before the common primordial normalization used in spectra.json.
The runner checks the 12 input checksums against the archived manifest
from 1749701 and both copies of the noise against each other. Use the
same one-CPU, 8 GiB, 15 minute allocation and no field outputs.

For N cells per side, W is the forward transform of the stored double
precision noise divided by N^(3/2). MUSIC stores x planes with z contiguous.
Transpose to the z,y,x order of GRAFIC before transforming. On nonzero
modes outside the Nyquist planes, define

    B = W sqrt[ music_pnorm (2 pi / L)^3 k^n_s ]
    delta = B T_b
    v_j = i k_j music_vfact B T_vb / k^2

Here k is in h/Mpc, L in Mpc/h and v in km/s. The archived natural
splines and signed transfer columns follow the parent estimator. These
equations assume periodic unshifted linear gas fields without a window,
phase inversion or amplitude fixing. Compare directly to forward GRAFIC
transforms divided by N^3. No amplitude or phase is fitted. A common
axis permutation, scale error or smoothing can survive the earlier ratio
test. Individual velocity components also probe errors invisible in
the divergence. The archive contains GR seeds, not MOND perturbations.

For each stored single precision value use half the larger neighbouring
spacing as an upper limit on one nearest rounding, including powers of
two and subnormals. Parseval bounds the root sum of weighted squared
Fourier errors over any subset by the global real-space RMS of these
limits. The same budget applies to all bands jointly. A ratio above
unity beyond numerical tolerance rules out final float32 rounding alone
under the assumed replay. A smaller ratio does not establish rounding
as the cause. Source constants printed at finite precision, differences
in transfer implementation and FFT roundoff remain separate effects.
The calculation tests the input files and does not verify the solver's
memory layout or time integration.

### From stored gas velocities to conservative momentum

At the header epoch, init_time.kjhan.f90 gives dfact = 1 and
vfact(1)/vfact(level) = a/H0. The factors containing the growth rate
and expansion function cancel at equal epochs. For a uniform unit
code box, dx_loc/dxini is the inverse comoving box length in Mpc.
Consequently a stored peculiar speed in km/s must be divided by
H0 L_Mpc / a and multiplied by the gas density to obtain momentum
density in code units. The density is the larger of 1 + delta_b and
the reader floor, multiplied by Omega_b/Omega_m. Unequal start epochs
require the full growth factors. An incorrect velocity amplitude already
present in a file survives the equal-epoch conversion.

The [reader test](../../../tests/test_parent_gas.f90) calls init_cosmo
and init_flow_fine on a complete uniform level. A second sequential
read in file order compares all four conservative fields, including
the signs of all three momenta. The comparison uses the header
directly and no vfact or growth function. The last output line gives
the branch, cell count, floored count, velocity unit in km/s and four
maximum absolute errors in code units.

The bounds-checked driver linked against the archived 1747147 CPU
objects passed single-rank synthetic tests with 512 cells per branch,
both with zero floors and after imposing two floor events. Maximum
absolute discrepancies were 2.78e-17 in density and 3.47e-18 in
momentum. Supplying the baryon-only fixture as LCDM failed the inventory
check. Only the test driver used compiler bounds checking.

The [Grammar runner](../../tools/qumond_parent_reader.sbatch) takes a
full revision and builds the current reader in isolation. One CPU,
32 GiB and two hours cover compilation and both 256 cubed gas tests.
The job reserves 4 GiB of free storage, verifies all eight original
file hashes and writes no field dumps. No namelist, time loop, dark
particles or gravity solver enters the test. The full parent check
remains pending. A pass would test gas ingestion only, independently
of the upstream white noise replay.

### Matched gravity evolution from the GR gas seed

The [paired job](../../tools/qumond_parent_step.sbatch) takes one full
revision. The solver is the archived CPU executable from 1747147.
The [projection and comparison](../../../tests/check_qumond_parent_step.py)
use the same four baryon-only GRAFIC fields from 1260246 for both
gravity laws. The job rescales the amplitudes to the common primordial
power and applies the Q branch velocity multiplier once. It removes DC
and retains integer wavevectors of length at most seven on the 25 Mpc/h
box. Both levels resolve the selected modes up to 1.7593 h/Mpc.
Block averaging on aligned cells produces 32 cubed and 16 cubed
volume averages of density contrast and each linear velocity component.
The projection does not conserve nonlinear density-weighted momentum.
The central four cells along each coarse axis define the refinement
mask. Verify the realized mesh by covering every fine cell exactly once
and reading the input density at each leaf.

The control uses baryons only, a common Lambda background, zero external
field, monatomic adiabatic gas and no active sources. Run Newtonian and
QUMOND gravity for two steps of 0.02 and four steps of 0.01 in
supercomoving time. Compare the volume norms and directions of the
signed differences at a common scale factor. Require a shared initial
Newtonian potential and density, mass conservation, positive internal
energy, matching gravity kicks and the correct physical acceleration
scale. A stable difference would isolate the response to gravity on
the prescribed mesh. Spatial convergence, AMR boundary effects,
relativistic MOND growth and a comparison with CDM remain open.

One Grammar CPU, 8 GiB, 15 minutes. Reserve 2 GiB for restricted
inputs, logs, leaf states and kick tables. No RAMSES dumps or backups.
Each effective namelist uses noutput=1, aout=1.1, tout=1d100 and both
periodic intervals at 1000000000. The launch log records all four
absolute paths and available storage. No archived ICs are modified.

### Initial acceleration at refinement interfaces

The [uniform reference](../../../tests/qumond_parent_force.py) averages
the same filtered 256 cubed overdensity onto periodic 32, 64 and 128
cubed meshes before solving either field equation. Compare both input
levels with the staged single precision files first. The uniform solve
retains double precision after filtering. The reference inverts the
seven-point Laplacian in Fourier space with the mean removed. For
QUMOND, form the normal Newtonian gradient across each face and average
the transverse cell gradients to the face. Apply the same simple
interpolation function as the pinned composite solver, take the flux
divergence and solve the second Poisson equation. A vanishing Newtonian
field contributes zero extra flux. Average the resulting vector forces
over each native leaf volume before forming residuals.

For the initial epoch only, report Newtonian, QUMOND and signed
QUMOND minus Newtonian acceleration differences in code units.
Compare the native field and the preceding uniform solution separately
against each uniform reference at higher resolution. For each vector,
normalize the volume-weighted RMS residual by the RMS of the reference
in the same region. Split each level into leaves sharing a face with
the other level and all remaining leaves. Count a periodic face once
per adjacent leaf. Report both sides separately. A large relative
residual in a weak field warrants checking the absolute RMS values.

This comparison mixes mesh resolution, source averaging, file rounding
and interface effects. The cell-centred native acceleration can also
differ from a volume average. Relative differences at a single epoch
cannot establish the accuracy of the evolved force. The Newtonian
branch includes gas alone. No CDM halo prediction enters this test.

### Independent spectral reference for the first gas force

The parent-step verifier now compares both finite-volume solutions
with a Fourier reference. Treat the filtered input as volume averages
of a band-limited periodic density on the unit box. The largest
retained integer wave number is seven. Recover the continuum Fourier
coefficients from the 32 cubed block averages by dividing by the
product of sinc(k_j/32) and the phase exp(i pi sum(k_j)/32).
Here sinc(x) = sin(pi x)/(pi x). Reconstruct the original 256 cubed
averages as an alias check. This convention interpolates the staged
source and does not recover unresolved initial power.

For each nonzero mode the Newtonian acceleration is i p k delta_k
divided by 2 pi |k|^2, with p from the initial solver epoch.
Evaluate both centre values and cell averages on levels four and
five. Verify restriction of averages across levels. The 32 entry
reports both native comparisons and the centre versus average shift
in each region. Every uniform grid is compared to the same analytic
leaf averages. Errors due to sampling location can thus be estimated
separately from the finite-difference error of the uniform reference.

At 32, 64 and 128 cells per side form the extra vector parallel to
the Newtonian centre acceleration with magnitude
sqrt(g^2/4 + a0 g) - g/2. Project each Fourier coefficient along
the wave vector to recover the gradient field. Remove the mean and
the three Nyquist planes. Average the sampled extra field over each
leaf and add the analytic Newtonian cell average for the total.
Compare both the total and the signed excess against the native
and uniform solutions and the preceding spectral resolution.

Nonlinear harmonics can alias into resolved modes. The projected
excess uses midpoint sampling within each leaf and has no claim to
exact volume integration. Inspect the inter-resolution residual
before interpreting a discrepancy at the coarse and fine interface.
Tests include oblique Fourier modes, a transverse perturbation, the
one-dimensional MOND solution, zero force and an unresolved input.
The comparison uses the existing parent-step runner with no extra
RAMSES solves or snapshots. No archived initial condition was evolved
during development of the spectral verifier.

### Initial velocity and momentum check on every gas leaf

Use `qumond_parent_step.sbatch REV --velocity` for the full paired
step with an isolated diagnostic build. Allow one Grammar CPU, 8 GiB
and up to one hour. Keep the same 2 GiB space reserve. Both output
clocks and periodic backups remain suppressed. The default invocation
still uses the archived binary and cannot check initial momenta.

The unmodified publication table contains density and potential
fields. The first kick table already follows hydrodynamic transport.
Neither records the initial momentum of every leaf. The optional
[diagnostic patch](../../tools/qumond_initial_gas.patch) writes
cell ID, level, density and three momentum components from uold
only at the first cosmological composite export. Apply only in a
new checkout of 1c16c4d, the solver revision of Grammar 1747147.
The input manifest records the patch, modified source, executable
and build options. Keep four small initial tables with the results.

At equal GRAFIC and simulation scale factors, dfact equals one.
The ratio vfact(1)/vfact(level) from amr/init_time.f90 equals a/H0.
The physical GRAFIC spacing in comoving Mpc divided by the unit-box
spacing is the box size L in comoving Mpc. The initialization in
patch/lagRamses/init_flow_fine.f90 therefore gives a code velocity
of a times the peculiar speed in km/s divided by H0 L. Use the
rounded header values. Join the table by cell ID and level and
verify density against the gravity input. Recover the three signed
velocities from momentum divided by density and compare with the
restricted files at each leaf using z,y,x storage order. Report
per-level RMS inputs and maximum component errors in km/s. Require
identical initial gas across gravity laws and step sizes.

Synthetic checks cover reordered rows, duplicate IDs, swapped axes,
a reversed component and repeated scale-factor conversion. The
compiled result remains unverified. A successful check validates
the staged fields at initialization only. No physical MOND transfer
or CDM component follows from the velocity conversion.

### Attribution of the signed convergence residual

The paired_convergence record in noise_replay.json separates velocity
errors in the two archived gas fields. For branch A and the other
branch B define

    X_A = (-i k dot v_A) T_vb,B / (music_vfact_A sqrt(music_pnorm_A))
    C = W sqrt[(2 pi/L)^3 k^n_s] T_vb,Q T_vb,L
    e_A = X_A - C.

Take weighted Euclidean norms with the stored real FFT multiplicities.
The paired residual is ||X_Q - X_L|| / ||X_L||. Check this ratio in
each band against spectra.json, which applies the common primordial
normalization and the target velocity conversion first. A common gain
error can cancel in this ratio. Retain ||e_A|| / ||C|| for each branch
and the real cross term Re <e_Q,e_L> / ||C||². Twice this signed term
is subtracted when forming the squared residual relative to C.

For velocity component rounding bounds b_j, the band allowance for
X_A is the norm of the three b_j times max(k |T_vb,B|) in the band,
divided by music_vfact_A sqrt(music_pnorm_A). This follows from
Cauchy-Schwarz and Parseval. Add the two allowances for the paired
residual. The retained-mode result uses one global allowance across
all bands. Interpret only excesses beyond numerical tolerance as
inconsistent with final float32 rounding alone under this replay.
The calculation does not fix high-frequency transfer sampling,
derive a MOND growing mode or establish matching zoom regions.

### Linear cold matter and gas sources at the parent cutoff

The parent spectra runner reads six additional files pinned in
lcdm_cdm.sha256. Only the LCDM branch uses particle fields. Check
the archived manifest and verify these files before and after use.
The linear_source.json record covers nonzero integer wavevectors of
length at most seven, before the 16³ and 32³ restriction averages.
The last row includes all 1418 signed modes and overlaps the other rows.

Scale the input fields to the common primordial normalization. Use
-i k dot psi_c for the first-order cold density, with displacements
in Mpc/h. Divide each negative velocity divergence by the archived
music_vfact to compare with the dimensionless signed velocity transfer.
For gas mass fraction f = Omega_b/Omega_m, use f times the gas field
plus (1-f) times the cold field. Compare the reconstructed density
with CAMB column 6 and the convergence with the mixture of columns
11 and 10, using zero-based indexing. Report relative residuals for
both species too. These comparisons share the archived white noise.

For each density contrast the proper peculiar Newtonian acceleration
has Fourier amplitude i k_hat times 3 H0² Omega delta / (2 a² k)
with comoving k in inverse length. Combine the two signed LCDM fields
before measuring the vector RMS. Report the baryon-only GR seed's
Newtonian input in the same units of m/s². Its comparison with LCDM
includes the different transfer functions. This Fourier calculation
omits nonlinear particle deposition, restriction windows, AMR and the
QUMOND field solve. The gas-only Newtonian evolution remains a separate
control. Matching these large-scale modes does not identify a matched
halo in the two cosmologies.

### Restricted two-fluid and gas-only initial conditions

Pass --paired-ic after the full revision to qumond_parent_spectra.sbatch
to create a new paired directory after the spectra calculations. The
default invocation leaves out this directory. The option writes 32
GRAFIC files totalling 2,367,232 bytes and a small field summary. It
starts no gravity solver. Verify artifacts.sha256 and the presence of
paired.json before using the files.

Both branches use the same 1418 signed wavevectors. For parent size n
and output size m, multiply each normalized Fourier coefficient by

    exp[i pi sum(j) (1/m - 1/n)] product_i sinc(j_i/m)/sinc(j_i/n)

where j is the signed integer mode and sinc uses pi in its argument.
This is the discrete average over n/m successive samples per axis
starting at each block boundary. The phase retains the shift between
parent and coarse cell centers. Compare the 16³ means against adjacent
32³ octets before rounding. Each scalar field is restricted separately,
as in the gas-only control. Velocities are linear fields, so the average
does not conserve the nonlinear product of density and velocity.

Rescale density contrast and particle displacement by the square root
of the common to archived power normalization. Apply the additional
branch-specific velocity factor only to peculiar velocities. Each
level carries the extended baryon header and a fixed refinement map.
The central four cells per axis on level four request refinement.
Only LCDM supplies the three CDM displacements and velocities. A future
reader run must check the actual particle masses, positions, velocities
and refinement coverage. No matched halo or physical MOND growth
history follows from this restricted pair.

### Particle assignment in the restricted LCDM control

The paired-ic option also writes lcdm.uniform_cic in paired.json.
Read back the rounded gas and three displacement arrays. Treat each
level separately as a complete periodic lattice with one equal-mass
cold particle per cell. In units of one mesh cell the displacement
is d = n ic_posc / 25 for the 25 Mpc/h box. Form the linear contrast
from the negative spectral divergence in comoving coordinates.
Compare with cell-centred cloud-in-cell assignment after displacement.

At a cell centre the assignment has different one-sided derivatives.
Scale the supplied displacement by a positive amplitude tending to
zero. Per axis a particle loses |d| from the home cell at first order
and sends |d| to the neighbour in the direction of motion. Sum the
three axis contributions before transforming. Differences between
the directional derivative and spectral divergence measure assignment
effects already present at first order. The remaining difference uses
the full displacement and includes products of shifts across axes.

Hold the staged gas modes fixed. Apply the same continuum Newtonian
force kernel to all three density fields on the common mode support.
Report proper acceleration RMS for the two total fields and the
change, plus both parts of the change and twice the signed cross
term. The total change squared equals the sum of both squared parts
and the cross term. The calculation excludes frequencies outside
the selected bands. No AMR interface, actual particle reader, discrete
Poisson solver, or time evolution enters the comparison.

### Signed relative velocity on the retained parent modes

The gas_minus_cdm_km_s entry in linear_source.json compares the LCDM
GRAFIC velocity vectors with two predictions at the actual wavevectors
before restriction. Apply the common amplitude normalization and the
LCDM peculiar velocity conversion to the gas minus cold vector V.
Use L = -i k_hat dot V and V_perp = V - i k_hat L. Keep the transverse
component because divergence alone cannot detect a solenoidal error.

For the same complex primordial mode A and zero-based transfer columns
T, compare L with both

    E = A (a H/h) (T[11] - T[10]) / k
    D = -A c T[12].

Here k uses h/Mpc and c uses km/s. The sign follows the lagCAMB scalar
outputs Transfer_Newt_vel_baryon, Transfer_Newt_vel_cdm and
Transfer_vel_baryon_cdm in fortran/equations.f90. The common metric
shift cancels from the two Newtonian velocity columns. The relative
column uses the opposite sign to the convergence convention. Evaluate
each column with the existing spline prescription before subtraction.
Differences between E and D include transfer table precision and
interpolation. The native table identity alone cannot quantify both.

For each band sum squared amplitudes with real FFT multiplicities.
The squared vector error against i k_hat D equals the transverse power
plus the powers of L-E and E-D and twice their real cross product.
Record RMS speeds in km/s and the signed cross term in (km/s)^2.
No division by a relative transfer or a vanishing relative speed is
required. The baryon-only GR seed has no physical CDM velocity field.
These restricted modes omit wavelengths larger than the box and all
integer mode lengths above seven. The RMS is conditional on the box
and realization and cannot estimate the cosmic streaming variance.

### Expected transfer differences on the padded Group 434 lattice

The zoom profile now adds zoom_lattice to comparison.json. The geometry
uses the 1272 cubed convolution patch of the archived LCDM trace as a
prospective test for the baryon-only table. The cell width is 25/4096
Mpc/h. A different trace or padding requires a new geometry check.

Count the occurrences of each squared index on one FFT axis from
−636 to 635. Cube the generating polynomial by zero-padded convolution.
The coefficient of degree j counts all triples with squared radius j.
Drop the origin and retain the single triple Nyquist corner. Check the
integer coefficients and total count against 1272 cubed minus one.
The first band starts at zero. Each shared edge belongs to the higher
band and the last band includes the corner.

Use natural cubic interpolation in log k for columns crossing zero and log
absolute transfer in log k for strictly one-sign columns, restoring the sign. Reject extrapolation.
For density and dimensionless convergence use multiplicity times
k^0.965 in the power sums. For the continuum longitudinal velocity
norm use k^(0.965−2) because each velocity amplitude gains one inverse
wavenumber. Common normalization factors cancel within a field.
Report the RMS ratio, signed correlation, RMS difference relative to
the second curve and the fraction of second-curve power at opposite
signs. Compare coarse_fixed with fine and fine with fine_tighter.
The first comparison includes changes in native transfer solutions
and in interpolation. The held-out fine-node test isolates interpolation.

The estimates assume common white noise in expectation and omit grid
filters, discrete velocity operators, restrictions between levels and
storage rounding. They do not measure realized powers or establish
physical accuracy of the GR seeds. The archived 1272228 run predates
the diagnostic. Only synthetic small cubes have tested the new path.

## Group 434 at z = 99

The parent and historical zoom profiles retain z = 49. The latter uses
a 1272³ convolution grid at level 12. For the enclosing Group 434 volume,
use the separate zoom99 profile. The [log excerpt](../lcdm_g434_enclosing_z99_1746560/convolution_grids.txt)
from job 1746560 records four passes with padded grid sides of 256, 248,
408, 728 and 1368 cells on levels 8 through 12. The pitch on each level
is 25 / 2^level in Mpc/h. The GRAFIC output dimensions do not specify the
convolution grid. Each level has its own upper band edge at its Fourier
corner. The requested fine CAMB cutoff is 640 inverse Mpc.

New samples and settings both record the redshift. Comparison requires
both to match the profile, so archived arrays without epoch metadata
cannot be used directly. Synthetic tests check epoch rejection and the
grid selection against all four passes. The zoom99 transfer calculation
has not run. This diagnostic tests sampling of baryon-only GR seeds.
It generates neither GRAFIC data nor a relativistic MOND transfer function.

### Reference spectrum for zoom99

The probe checks the SHA-256 of the full 13-column CAMB table against
[the original manifest](../lcdm_g434_enclosing_z99_1746560/measured/artifacts.sha256).
Columns 1, 3 and 12 (one-based) give k/h, baryon density and Newtonian
baryon velocity convergence. The probe compares fine_tighter to the
archived ΛCDM table at the same primordial amplitude and tilt. For each
Fourier band, the square of rms_ratio gives the ratio of summed powers.
The signed correlation assumes common primordial phases.

CAMB divides the negative velocity divergence by aH. For a longitudinal
mode the peculiar speed amplitude therefore carries a factor aH/k.
The factor a/k is common at fixed epoch and wavenumber. Only the speed
statistic multiplies each convergence transfer by its own H(99), in
km/s/Mpc. The archived ΛCDM parameters follow
[the original generator](../../tools/lcdm_g205_z99_highk_camb.py).
The probe recomputes its background with radiation included.

The reference used default accuracy and 200 samples per log interval.
The comparison includes differences in numerical accuracy. Neither
MUSIC normalization nor subsequent QUMOND gravity enters these ratios.
