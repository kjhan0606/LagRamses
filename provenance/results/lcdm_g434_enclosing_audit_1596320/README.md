# Group 434 expanded-region initial-condition audit

Grammar job `1596320` completed in 54 seconds with exit code `0:0`, using two CPUs and a 16 GiB allocation on `grammar022`. It read the existing fields from MUSIC job `1596136` using revision `30fe7a18f413e60fea1614763798745e92852145`. The outer job's original strict white-noise hash failure is preserved. The follow-up verified the source checksums before and after the audit. It generated zero IC fields and zero RAMSES snapshots. [Accounting](slurm_accounting.txt) · [Output policy](output_policy.txt) · [Input checksums](source_fields.sha256) · [Archived result checksums](selected_artifacts.sha256)

## Trace coverage and registered phases

All 2,196 traced base cells have their full set of 4,096 level-12 children marked, or 8,994,816 marked cells within the trace. The masked total on the full level-12 rectangle is 54,186,424 cells, compared with 43,848,568 in the point-trace ICs. The registered level-8 white noise has an RMS difference of \(1.03\times10^{-17}\) and a maximum difference of \(2.78\times10^{-17}\) from the archived Group 434 reference, within the \(1.78\times10^{-15}\) tolerance. The phase comparison applies to level 8, and the mask coverage describes the initial region. It does not measure the final halo's particle count or contamination. [Coverage and roundoff comparison](enclosing_audit.json) · [Previous Group 434 ICs](../lcdm_g434_multifluid_l12_1594575/README.md)

## Gas and dark-matter field checks

All density, velocity, displacement and refinement records in the five level arrays passed the geometry and finite-value checks. The numbers below use the same-level GRAFIC mask. The velocity comparison subtracts components at matching array indices, before particle displacements and AMR interpolation.

| Level | Marked GRAFIC cells | Marked cells with \(\delta_b\leq-1\) | Baryon speed RMS (km/s) | CDM speed RMS (km/s) | Relative speed RMS (km/s) |
|---:|---:|---:|---:|---:|---:|
| 8 | 15,116 | 0 | 17.780 | 18.036 | 0.256 |
| 9 | 112,271 | 0 | 17.880 | 18.138 | 0.257 |
| 10 | 863,779 | 0 | 17.928 | 18.187 | 0.259 |
| 11 | 6,773,303 | 1 | 17.949 | 18.208 | 0.260 |
| 12 | 54,186,424 | 34 | 17.951 | 18.210 | 0.263 |

At level 12 the minimum marked contrast is −1.3945. The full rectangle has 120 cells with \(\delta_b\leq-1\). The 34 marked cells are about 0.63 per million of the input mask, compared with 33 of 43,848,568 marked cells in the prior ICs. RAMSES can refine outside this input mask and apply its density floor to positive subthreshold values. The prepared reader will measure the actual density correction and hierarchy under the same settings used for the point-trace ICs. [Full array and masked statistics](geometry_audit.json) · [Prior scalar audit](../lcdm_g434_ic_scalars_1595547/README.md) · [Reader settings](../lcdm_g434_density_reader_1595548/README.md#no-output-reader-for-the-expanded-region)

## Parent-grid coherence and power

After undoing the periodic zoom shift, the gas density has correlation 0.999793 with the uniform parent, with an RMS difference of 2.034% of the parent's RMS. The point-trace ICs gave 0.999822 and 1.887%, respectively. The six baryonic and CDM velocity-component correlations remain above 0.99993. [Parent-grid comparison](analysis/summary.json)

In the highest audited shell, \(12.06\)–\(16.08\,h\,\mathrm{Mpc}^{-1}\), the ratios of measured power to the MUSIC input are 1.0018 for gas density, 0.9454 for CDM density, and about 0.9485 for both velocity fields. The ratios differ from those of the point-trace ICs by less than \(10^{-4}\) in this shell. This power deficit persists after the geometry change and is already present on the parent grid. The comparison spans the reported shells and leaves the full level-12 spectrum and evolved force convergence open. [CAMB and MUSIC shell comparison](analysis/camb/summary.json) · [Previous shell comparison](../lcdm_g434_multifluid_l12_1594575/camb_summary.json)

## Testing an earlier starting epoch

At redshift 49 the expanded L12 refinement mask contains 34 cells with nonpositive gas density. Moving the start to redshift 99 changes the relative growth of the baryonic and CDM perturbations. The two archived GR CAMB tables give the following transfer-amplitude ratios, evaluated by linear interpolation of each signed transfer in log wavenumber. Both tables use CAMB 1.6.5 and 200 samples per log interval. The velocity columns give the transfer of the dimensionless Newtonian-gauge velocity divergence. [CAMB variable definitions](https://camb.readthedocs.io/en/latest/transfer_variables.html)

| Wavenumber (h/Mpc) | Baryon density, z99/z49 | CDM density | Baryon velocity divergence | CDM velocity divergence |
| ---: | ---: | ---: | ---: | ---: |
| 0.1 | 0.41733 | 0.51788 | 0.48314 | 0.50287 |
| 1 | 0.43722 | 0.51547 | 0.48899 | 0.50189 |
| 100 | 0.43927 | 0.51588 | 0.48913 | 0.50258 |
| 500 | 0.47340 | 0.52384 | 0.45716 | 0.51530 |

The earlier z99 table from job 1290351_1 reaches 595.78 h/Mpc. In the 25 Mpc/h box, the level-12 axis Nyquist wavenumber is 514.72 h/Mpc and the cube corner is 891.52 h/Mpc. The [Grammar job script](../../tools/lcdm_g434_enclosing_z99.sbatch) requests a fresh z99 transfer with the z49 upper limit and normalization settings. It restarts the same single-thread MUSIC executable from private copies of all five white-noise caches from job 1596136. It checks the registered masks cell by cell and measures both the number of cells below one tenth of the background baryon density and the sum required to reach that threshold at each level and epoch. The masks include cells that RAMSES may later refine. The z99 fields await generation.

The [RAMSES density reader](../../tools/lcdm_g434_l12_density_reader.sbatch) accepts the completed z99 job through `--enclosing-z99 FULL_GIT_REVISION IC_JOB_ID`. The reader checks the 60 field checksums and verifies the starting scale factor from the RAMSES log. It uses the same detailed density-floor build and no-snapshot schedule as `--enclosing-detail` for the expanded z49 region. The matched readers will measure the mass added on actual AMR leaves at both epochs. The archived z49 log and an altered-epoch fixture verified the new epoch check. The z99 reader calculation remains pending.

## Comparing the two RAMSES starts

The detailed readers check both starting epochs, including z=49 for the thermal control. Use the two nonthermal detailed readers for the matched comparison. The [comparison program](../../tools/lcdm_compare_start_density_floors.py) verifies logged epochs, ranks, executable, namelist and cosmological parameters. It reads the initial mesh before time integration. Each oct contains eight cells and each child oct removes one leaf at its parent level. Equal leaf counts at all five levels are required for the paired summary. Equal counts alone cannot establish equal positions. The z=99 generation job checks the actual refinement maps.

The paired leaf budget reports z=99 minus z=49 changes in counts and added gas mass. Only the final initialization pass on each level contributes. Separate nonpositive densities from positive densities below the floor. For older logs with only bounds, the mass difference remains undefined. The integrated correction refers to the entire initialized hierarchy. It cannot be assigned to the final halo without tracing those cells. The [regression tests](../../tools/test_lcdm_compare_start_density_floors.py) recover the earlier point-trace initial mesh and exercise repeated passes, different mesh sizes and legacy bounds. No expanded-region reader result is implied.

## Localizing density deficits to the traced initial volume

The matched z99 generation job now writes trace_density.json using the [traced density comparison](../../tools/lcdm_g434_trace_density.py). For each epoch the program applies the MUSIC periodic shift to the same 2,196 parent cells, subtracts the level-12 rectangle origin in fine-cell units and reads every 16 × 16 × 16 block in GRAFIC z,y,x storage order. It requires all 8,994,816 children to be marked. The archived z49 density and mask headers agree on dimensions (488, 676, 392) and origin (1810, 1698, 1850) in x,y,z order.

The paired report counts threshold crossings in both directions at the same initial grid index. It records nonpositive gas densities separately from densities below one tenth of the background. The sum of max(0, −0.9 − δb) divided by the number of traced children measures the hypothetical floor addition relative to the background gas mass of this initial volume. It does not measure the correction to RAMSES leaves, final halo membership or a final galaxy particle count. The [tests](../../tools/test_g434_trace_density.py) exercise the record order, offset mapping, mask gaps, epoch mismatch and threshold transitions. The z99 field comparison awaits generation.

## Signed response of the registered parent modes

The [mode comparison](../../tools/lcdm_g434_mode_pairs.py) in the z99 generator uses the periodic 256 cubed grid. For each nonzero Fourier mode below half the axis Nyquist frequency, it predicts the complex z99 amplitude from the corresponding z49 amplitude. It uses the gas density directly, minus the divergence of the CDM displacement for linear CDM density, and minus the velocity divergence for each species. The relative velocity diagnostic subtracts the two predicted divergences before comparison with the measured difference. It never divides by the relative transfer. It does not test the transverse velocity.

Two predictors separate normalization from changes in the realized modes. The first uses the ratio of signed CAMB transfer columns with the MUSIC vfact ratio for velocities. This is a hybrid diagnostic. The second uses square roots of the MUSIC input powers, signs from CAMB and the same velocity conversion. Common factors of k and Fourier volume cancel at fixed mode. The [z49 archive](analysis/camb/summary.json) records different velocity factors for MUSIC and CAMB, 396.862 and 399.760 respectively. Neither predictor independently verifies absolute normalization at both epochs.

For each shell parent_mode_pairs.json reports the real cross power divided by predicted power, the normalized real cross correlation, the power ratio and the RMS complex residual divided by predicted RMS. Half-spectrum weights reconstruct the full mode count. A sign reversal leaves the power ratio at unity but gives gain and correlation of minus one. The [synthetic tests](../../tools/test_g434_mode_pairs.py) check this case, the Cartesian divergence signs and order, the velocity factor and a vanishing initial relative mode. This comparison awaits generated z99 fields and does not measure level-12 power.

## High-frequency response inside the L12 refinement mask

The original MUSIC configuration log records four reads of each of the five noise files, spanning levels 8 to 12. The [matched start runner](../../tools/lcdm_g434_enclosing_z99.sbatch) compares these counts with the restart, rejects noise regeneration, and checks the copied cache hashes again after generation. The fine-cache checks establish consistency with the files available at restart. Only the base file also has a digest in the archived source-field manifest.

The [fine-grid comparison](../../tools/lcdm_g434_fine_modes.py) selects a cube using only the common mask and the mean registered position of traced parent cell centres. It tries widths 128, 96 and 64 fine cells, choosing the nearest fully marked cube at the first feasible width. The same integer bounds apply to both epochs. The cube need not consist entirely of traced cells. Its global lower corner and width are in fine_mode_pairs.json.

Subtract each field's Hann-weighted mean and apply the same separable Hann window at both epochs. Compare complex Fourier amplitudes from 64 h/Mpc to the grid corner using MUSIC power ratios with CAMB transfer signs and the logged velocity factors. Sum Cartesian component powers and cross terms for CDM displacement and for both velocity fields. The gas density is a scalar. Frequencies above the axis Nyquist sample incomplete shells. Window mixing and the selected subvolume preclude an absolute periodic power interpretation. The diagnostic tests local phase and amplitude consistency and cannot establish final halo resolution. The [tests](../../tools/test_g434_fine_modes.py) cover an off-centre refined region, a mask hole and opposite signs at equal power.
