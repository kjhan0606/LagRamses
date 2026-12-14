# Group 434 ΛCDM level-12 initial fields

Grammar job `1594575` generated the two-fluid MUSIC initial conditions at redshift 49 for the photometrically selected group 434. It ran on `grammar025` on 2 December 2026 and completed in 22 minutes 43 seconds with Slurm state `COMPLETED` and exit code `0:0`. The MUSIC step's maximum resident memory was 48,406,864 KiB. The IC and working files occupy 26,501,272,945 bytes. No RAMSES evolution was run.

The source revision was `81ce1803c7646121952e5ee7e46585a6121ede52`. The original output is `/gpfs/kjhan/RAR_QUMOND/initial_conditions/lcdm_g434_multifluid_l12_1594575`. The effective configuration, input and parent checksums, original artifact manifest, job script, completion marker, and compact audit outputs are archived here. The large initial fields remain in the original output directory.

All 2,196 traced parent cells are covered by the level-8 refinement map. After registering the base-grid shift, the gas-density field has Pearson correlation 0.99982196 with the parent field and an RMS difference of 0.01887 times the parent RMS. The componentwise gas and CDM base-grid velocity correlations exceed 0.99993. These are descriptive field checks; they do not establish evolved-halo particle count, contamination, or force convergence.

## Finest mask within the parent halo trace

We matched the archived trace IDs to the redshift-zero DMO parent snapshot and measured the particle radii from the periodic HOP center. The provisional parent $R_{200c}$ is 115.25 kpc. We applied the MUSIC shift to the inferred initial cell of each ID and counted marked cells in each corresponding $16^3$ block of `level_012/ic_refmap`. The GRAFIC header fixes the finest mesh spacing and origin and gives an inferred CDM particle mass of 24,891 solar masses. [Trace definition and parent snapshot](../lcdm_photometric_zoom_1578501/README.md) · [Coverage script](audit_trace_coverage.py) · [Counts and input hashes](trace_coverage.json)

| Radius in the parent snapshot | Parent cells | Partially marked parent cells | Marked level-12 cells / total in trace | Marked volume | Marked volume with one parent-cell buffer |
| --- | ---: | ---: | ---: | ---: | ---: |
| $R_{200c}$ | 1,336 | 2 | 5,471,440 / 5,472,256 | 99.9851% | 98.3052% |
| $2R_{200c}$ | 1,907 | 5 | 7,808,248 / 7,811,072 | 99.9638% | 98.0623% |
| $3R_{200c}$ | 2,196 | 12 | 8,983,880 / 8,994,816 | 99.8784% | 96.6433% |

Every traced parent cell has some finest coverage. The two partly covered cells in the $R_{200c}$ trace contain 3,824 and 3,552 marked level-12 cells out of 4,096 each. Their associated parent particles have final radii of 0.807 and 0.523 $R_{200c}$. The buffer includes every parent cell touching a traced cell at a face, edge or corner, with periodic wrapping. Each ratio is an initial volume fraction for particles selected at redshift zero.

The count of 5.47 million marked cells supports the previously estimated particle budget if the descendants of the traced volumes stay in the halo. The density initialization expanded the AMR hierarchy beyond the geometric mask. A saved state is still needed to measure how particles of each mass occupy the mesh. The evolved zoom must count the finest CDM particles and measure the low-resolution mass fraction in the new halo's $R_{200c}$. If the extent of the finest region needs increasing, the MUSIC ellipsoid can be specified using vertices of the traced cells. The current point file uses cell centers, and the ellipsoid plugin expands the finest region by one finest-cell width. The general padding parameter sets coarser-level envelopes. Coverage should be checked on the new mask before using a larger region. [AMR spatial check](../lcdm_g434_density_reader_1595548/README.md)

### Evolved halo particle inventory

The [snapshot reader](../../tools/lcdm_zoom_halo_particles.py) measures the finest and coarser CDM counts, masses and coarse fraction of CDM mass inside $R_{200c}$, $2R_{200c}$ and $3R_{200c}$. It uses the native `ptypep` code for CDM, the physical-to-comoving radius conversion at the snapshot epoch, and minimum-image periodic distances. It reports the distance to the closest coarse CDM particle and whether the count inside $R_{200c}$ reaches one million finest CDM particles. For the Group 434 two-fluid ICs the input finest mass is `1.2274346469591062e-11` in code units, corresponding to approximately 24,891 solar masses.

Supply the evolved halo centre in the snapshot's translated box frame and the physical $R_{200c}$ from the halo catalogue at the same epoch. In a hydro run the catalogue needs the total enclosed gravitating mass to define $R_{200c}$. The reported contamination denominator is CDM mass. This particle inventory addresses the CDM sampling requirement. The gas and stellar resolution and the convergence of the measured rotation curve require their own checks.

```sh
python provenance/tools/lcdm_zoom_halo_particles.py SNAPSHOT NEW_INVENTORY.json \
    --center-box X Y Z --r200c-kpc R200C_KPC --aexp CATALOGUE_AEXP \
    --finest-mass-code 1.2274346469591062e-11
```

The native HDF5 particle layout was checked against archived DMO and seeded stellar/AGN outputs. A synthetic snapshot at $a=0.5$ recovered the expected counts and mass fractions with a halo crossing a box face and excluded non-CDM particles even when they shared a CDM mass. It rejected an incorrect epoch and invalid mass and radius inputs. The evolved Group 434 catalogue and snapshot are still needed for the measured halo counts.

### Physical force-resolution budget

The MUSIC box spans \(25\,h^{-1}\,\mathrm{Mpc}\) with \(h=0.6736\). The level-12 initial cell is 0.181 kpc at \(z=49\) and 9.061 kpc at \(z=0\) if the mesh stays at that level. In the evolved analogue of NGC 2403, the innermost comparison radius of 1.06 kpc and the fixed-source vertical scales of 0.241 kpc for stars and 0.200 kpc for gas place distinct demands on force sampling. The DDO 154 pilot uses the same box only to translate its comparison scales into equivalent AMR levels. Its Iorio rings retained after the 1 kpc cut start at 1.175 kpc, and its adopted stellar and gas heights are 0.1045 and 0.200 kpc. [NGC 2403 force inputs](../ngc2403_fr02_boxes_20261118/README.md) · [DDO 154 source and radius selection](../ddo154_fixed_source_inputs_20261202/README.md)

| AMR level at \(z=0\) | Cell width (kpc) | NGC 2403 innermost radius / cell | NGC 2403 gas height / cell | DDO 154 stellar height / cell | NGC 2403 estimated finest octs in source cylinder |
|---:|---:|---:|---:|---:|---:|
| 12 | 9.0610 | 0.12 | 0.02 | 0.01 | — |
| 18 | 0.1416 | 7.49 | 1.41 | 0.74 | 0.152 million |
| 19 | 0.0708 | 14.97 | 2.83 | 1.48 | 1.217 million |
| 20 | 0.0354 | 29.95 | 5.65 | 2.95 | 9.734 million |

The oct estimate divides the volume of a disk-aligned cylinder by the volume of an oct at the requested level. Its radius reaches the edge of the fixed-source gas taper, 23.855 kpc, and its half-height is four times the larger of the two scale heights, 0.966 kpc. Increasing the level by one increases this geometric estimate by a factor of eight. The estimate describes the finest layer of a fully covered cylindrical region. Boundary octs, parent levels, ghost grids, particle storage, time stepping, and additional adaptive refinement require separate measurements.

Level 19 is the first AMR level in this box with cells finer than the 0.125 kpc uniform NGC 2403 force calculation at \(z=0\). Levels 18 and 19 bracket the uniform cell size. A force comparison on levels 19 and 20 can measure the remaining resolution sensitivity while keeping the prescribed stars, gas, analysis radii, and boundary treatment fixed. Evaluate changes in circular speed and radial acceleration at each retained radius, with special attention to the inner rings, against the observational error and the measured model differences. Record the actual mesh levels at the force sample locations and keep the evolved halo particle inventory separate. [Geometry calculation](audit_force_geometry.py) · [Measured inputs and estimates](force_geometry.json)

The [ring reader](../../tools/rar_zoom_ring_forces.py) follows the saved `son_flag` hierarchy for each sampled position. It records the leaf-level histogram and minimum, median, and maximum physical cell width for each radius and height. It reads the containing leaf's stored gravity, subtracts the acceleration at the chosen centre, and projects onto radial and tangential directions. The reader uses the run's recorded length and time units when the matching snapshot information file is present. It checks the epoch, Hubble constant and ratio of units against the HDF5 header. With HDF5 alone the reader derives the units using the standard Mpc and records the source of the conversion. The force-equivalent speed uses the median inward radial force and describes only gravitational support. The code uses the containing leaf value without interpolation. Across models, match the output epoch and physical sample radii and derive the centre and disc orientation at that epoch. [Cosmological units](../../../amr/units.f90)

```sh
python provenance/tools/rar_zoom_ring_forces.py SNAPSHOT NEW_RINGS.json \
    --center-box X Y Z --normal NX NY NZ --radius-kpc 1.06 5 10 20.87 \
    --height-kpc 0 0.2 -0.2
```

A synthetic two-level periodic snapshot recovered the expected wrapped ring positions, mixed leaf coverage, forces and physical cell widths at scale factor 0.5. The code rejected a refined cell with a missing deeper leaf. Direct field reads from one stored leaf per level in the archived stellar/AGN snapshot matched the traced forces exactly. This prepares the spatial and force-sampling checks for future cosmological zoom snapshots. [Archived stellar and AGN output](../rar_native_sink_1279535/README.md)

For a controlled force comparison, apply the ring reader to each resolution with the same source, gravity law, box, epoch, and ring arguments. The [paired readback](../../tools/rar_zoom_force_convergence.py) checks the ring coordinates and snapshot units and reports the signed changes in the median inward acceleration and force-equivalent speed. It reports the measured maximum leaf width and the number of azimuths sharing the centre cell at each resolution. A small force change alone cannot establish convergence at radii with unchanged cell coverage. Compare the measured changes with the observational uncertainties and the model separation for the selected rings. The source equality and intended resolution change are properties of the simulation inputs and need verification independently of the readback.

\`\`\`sh
python provenance/tools/rar_zoom_force_convergence.py COARSER_RINGS.json FINER_RINGS.json NEW_COMPARISON.json
\`\`\`

The regression uses two synthetic HDF5 meshes of 1 and 0.5 kpc with the same harmonic force and samples both at 2.25 kpc. The discrete sampling changes the median acceleration from 0.3125 to 0.28125 in the test's dimensionless force units. The reader reproduces both values and rejects a mismatched centre, normal, epoch, or ring set. The Group 434 applications await the corresponding force outputs.

#### Readback from the evolved Group 205 feasibility run

The ring reader also counts the distinct stored leaf cells at each radius, the largest number of azimuths sharing a leaf, and the number that share the centre's leaf. It identifies a leaf by its level and its row within that level. These counts show repeated samples of the stored field. They do not measure force convergence.

The [readback](group205_z0_ring_readback.json) uses the final DMO snapshot of Grammar job 1272151 and the selected halo centre in the zoom frame from analysis job 1272778. It places 64 equally spaced samples per ring in a box-aligned plane through that centre, with normal `(0, 0, 1)`. The plane serves as a geometry check because the snapshot has no disc. Each sample lies at level 9 with a cell width of 72.35 kpc using the recorded units. The earlier HDF5-only conversion gave 72.49 kpc. The snapshot information file has SHA-256 `d1a6353cd9bf211d6ab853ecb66361317b1bfd0bb5cd9109caa04c2c78d69a86`.

| Radius (kpc) | Distinct leaf cells | Azimuths sharing the centre's leaf |
|---:|---:|---:|
| 1.06 | 1 | 64 |
| 5.00 | 1 | 64 |
| 10.00 | 1 | 64 |
| 20.87 | 2 | 51 |

Sampling the centre's leaf returns the same stored acceleration as at the centre, so the centre-subtracted force is zero at those samples. The median inward force is zero on all four rings and yields no force-equivalent speed. The measurement confirms that this feasibility run cannot resolve the radii used in the NGC 2403 comparison, even though the halo passed the coarse-particle contamination check. The final Group 434 snapshot will need its own cell-occupancy and force-convergence measurements.

A direct coordinate calculation reproduced the four level-9 cell histograms. A separate two-level fixture verified shared samples when a ring crosses a refinement boundary and the periodic face. The HDF5 snapshot path and the exact centre are in the JSON. The original run manifest records snapshot SHA-256 `ddc50bec7b13f7c4fcdc1e68d17d9073a90ad3951dab737876b45c99b9e7a2fc`. The centre's source is `/gpfs/kjhan/RAR_QUMOND/analysis/lcdm_z0_group205_zoom_contamination_shifted_1272778/summary.json`, with SHA-256 `87fbce2bb4af01eea30756aa31dffa98fc893c1924db3a0c2f546ded1d4e1585`.

The [particle readback](group205_z0_particle_readback.json) now uses the same recorded box length as the ring reader and derives the mass unit from the recorded length and density. At the previously catalogued radius of 142.822 kpc, the same snapshot gives 20,377 finest particles with the recorded conversion and 20,341 with HDF5-only cosmological units. Both conversions give zero coarser CDM particles within three times that radius. The comparison varies only the units at a fixed catalogue radius. The Group 434 particle count requires an evolved halo catalogue.

### Ellipsoid covering the full traced cells

We reconstructed the geometric mask from the center and quadratic-form matrix in the original MUSIC log. The calculation adds one finest-cell width to each principal semiaxis, applies minimum-image coordinates and tests the first child-cell center in each oct. An accepted oct marks eight cells. The reconstructed counts match the stored counts in all 2,196 traced parent cells, including the twelve incomplete blocks. The reconstruction gives 43,848,592 marked cells across the entire fine mask, compared with 43,848,568 in the GRAFIC file. The geometry uses the log's six-decimal coefficients and double-precision arithmetic. [Design script](design_enclosing_ellipsoid.py) · [Full measurements and coefficients](ellipsoid_design.json)

We preserve the center and principal directions and scale all semiaxes by the largest unpadded ellipsoidal radius among the vertices of the selected parent cells. The quadratic form is convex over each unwrapped cell, so inclusion of all eight vertices encloses the entire cell. The MUSIC expansion adds a further finest-cell width. The additional buffer option encloses the cells sharing a face, edge, or corner with any of the traced cells.

| Geometry | Parent cells targeted | Increase in unpadded semiaxes | Estimated marked level-12 cells |
| --- | ---: | ---: | ---: |
| Full $3R_{200c}$ trace volumes | 2,196 | 7.35% | 54.19 million |
| Full trace plus one parent-cell buffer | 4,373 | 22.12% | 79.65 million |

The full-trace candidate increases the marked-cell count by about 24%. The estimates refer to the marked volume. The full Fourier work arrays and storage requirements depend on the padded rectangular grids. The setup fragment supplies the full-trace matrix in unshifted coordinates. Merge its keys into the archived setup and remove the point-file key so MUSIC selects the explicit matrix. A future generation must verify the output mask, registered white noise, and density and velocity fields for the new geometry. [MUSIC setup fragment](enclosing_ellipsoid.ini)

### Initial-condition generation with the enclosing region

The existing [Grammar generator](../../tools/lcdm_photometric_g434_l12_ic.sbatch) accepts `FULL_GIT_REVISION --enclosing`. Request `--cpus-per-task=1 --job-name=rar-g434-enclosing` when submitting this variant. It uses a single MUSIC thread because the archived build shares a CAMB interpolation cache across threads. The run requests 128 GiB and up to three hours. The previous 4-CPU point-trace run used about 46 GiB of resident memory and wrote 26.5 GB of IC and working data. For the larger geometry, the planning estimate is about 40 GB. The script checks for 128 GiB free before the run and checks the actual IC and work size against a 96 GiB budget afterward. The observed GPFS free space during preparation was around 60 TiB. The job generates redshift-49 fields at levels 8–12 and requests zero RAMSES snapshots.

The [preparation and verification tool](../../tools/lcdm_g434_enclosing.py) replaces the geometry keys in a private copy of the MUSIC configuration and preserves the cosmology, transfer table, and five white-noise seeds. The effective file is written to `/gpfs/kjhan/RAR_QUMOND/initial_conditions/lcdm_g434_multifluid_l12_enclosing_JOBID/g434/music.conf`. The existing field checks measure finite density and velocity arrays, base-grid coherence and CAMB shell spectra. The additional check requires all 2,196 traced cells to have 4,096 marked level-12 children and verifies the entire level-8 white noise byte for byte after reversing the recorded periodic shift. The matched-parent check applies to level 8. Fine-level phase matching and the evolved halo inventory require their own measurements.

The shell syntax and effective settings passed verification. The geometric check reproduced the twelve partly covered cells in the archived run while confirming the registered parent phases. A fully covered synthetic mask passed with the matching reference and failed with the wrong phase checksum.

After user approval, Grammar job `1596136` started on `grammar002` at 22:45:39 KST on 2 December 2026. It uses revision `465a0495c93a48a9c2d730ce8d81384e53543d4c`, one CPU, 128 GiB, and a three-hour limit. The effective file under `/gpfs/kjhan/RAR_QUMOND/initial_conditions/lcdm_g434_multifluid_l12_enclosing_1596136/g434/music.conf` contains the explicit center and matrix. The launch check observed MUSIC generating the white-noise grids. The final ICs and coverage audit were still in progress at that check.

### Parent noise comparison during job 1596136

The domain shift is the same as in job `1594575`. The generated level-8 white-noise file differs at the byte level. Of 16,777,216 registered double-precision values, 13,465,952 are exactly equal. The RMS difference is 1.03 × 10⁻¹⁷ and the maximum difference is 2.78 × 10⁻¹⁷ at a reference RMS of 1.00014. The differences are consistent with changing the order of the OpenMP reduction used to subtract the white-noise mean. The original generator used four threads and the enclosing-region job uses one. This comparison measures only the level-8 grid. [Independent comparison and both hashes](parent_noise_1596136.json)

The enclosing check now verifies the original reference hashes and records both the bitwise match and the numerical difference. It accepts a maximum registered difference of eight double-precision machine epsilons times the reference RMS. A small periodic fixture verified exact matching after a nonzero relative shift, agreement within roundoff, and rejection of a changed value. The run submitted at `465a049` has a private copy of the original strict hash test. With the observed bytes, that copy will report a failure even if MUSIC completes and the finest mask passes the geometry test. The running job retains its submitted inputs and checker.

The [read-only postprocessing script](../../tools/lcdm_g434_enclosing_postprocess.sbatch) is prepared for the strict-hash failure case. It requires Slurm to record a successful MUSIC step and the original check to report full trace coverage. It then repeats the numerical phase check and performs the density, velocity, and spectral audits on the generated fields. It writes a new analysis directory, verifies the source files before and after the analysis, and requests no new MUSIC fields or RAMSES snapshots. The Grammar request is two CPUs, 16 GiB, and at most one hour. The source job was still in its level-12 FFT progression when the recovery was prepared.

### Completed field generation for the expanded region

The MUSIC step `1596136.0` completed at 23:35:31 KST on 2 December 2026 with exit code `0:0`, elapsed time 49 min 49 s, and peak resident memory 65,581,984 KiB. The run wrote 32,548,245,277 bytes of IC and working files. All 60 expected GRAFIC files exist with matching headers within each level and the expected total record sizes. At level 12, each field has a rectangular shape of \(488\times676\times392\). The generator's input manifest and the parent-input manifest both verify. [Slurm accounting](slurm_accounting_1596136.txt)

The original verifier found that all 2,196 traced parent cells have all 4,096 of their finest children marked, for 8,994,816 of 8,994,816 possible marked children. The original batch exited `1:0` because the registered white-noise bytes fail its exact hash test. Both recorded hashes match the arrays compared earlier to numerical roundoff. The original files and failure marker remain preserved. [Original geometry and hash report](enclosing_audit_1596136.json) · [Independent phase comparison](parent_noise_1596136.json)

After approval, Grammar job `1596320` completed the read-only audit of these generated fields and the parent-grid spectra. [Verified results](../lcdm_g434_enclosing_audit_1596320/README.md)

### Gas and dark-matter fields inside the refinement mask

The [geometry checker](../../tools/lcdm_photometric_l12_geometry.py) now streams matching GRAFIC planes across fields. At each level it retains the full-array extrema and counts and also reports the density contrast extrema and the count with \(\delta_b\leq -1\) in cells marked by that level's refinement mask. The same marked cells supply the RMS and peak baryon speed, CDM speed, and magnitude of the baryon–CDM velocity difference. The subtraction uses matching array indices before CDM particle displacements and AMR interpolation. The refinement map can also include cells subsequently split by the reader.

The prepared [read-only Grammar recovery](../../tools/lcdm_g434_enclosing_postprocess.sbatch) will use these statistics when submitted with the updated revision. A two-level synthetic GRAFIC fixture reproduced the existing report fields and matched the new mask-restricted density and speed values analytically. The fixture separately verified rejection of a nonbinary mask and a nonfinite velocity outside the marked cells. No generated Group 434 fields were used in this fixture.

### White noise at common refined coordinates

Both runs stored all five noise caches and proceeded to the displacement calculation. To compare finer levels we use the separate density-convolution hierarchy in the MUSIC log. Its relative offsets give absolute offsets by the rule `absolute[level] = 2 * (absolute[level-1] + offset[level])`. The origin of each full cache then subtracts the domain shift in same-level cells and one quarter of the cache width. The two runs have different convolution dimensions. In particular, the level-12 cache grows from a cube of side 1,272 to side 1,368. [Sampling and coordinate code](audit_refined_noise.py) · [Measured statistics and sample hashes](refined_noise_1596136.json)

For each of the 2,196 traced parent cells we compare the central cube of side two at level 9 and of side four at levels 10–12. We register both noise arrays to the same original periodic coordinates. All requested sample points lie within both caches. The samples include every level-9 descendant of the selected parent cells. At levels 10–12 they measure a central subset. The statistics describe the stored constrained random fields.

| Level | Samples | Relative RMS difference | Relative RMS after subtracting each sample cube's mean | Pearson correlation | Different signs |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 9 | 17,568 | 1.478% | 1.132% | 0.999891 | 80 |
| 10 | 140,544 | 1.203% | 1.168% | 0.999928 | 502 |
| 11 | 140,544 | 0.972% | 0.951% | 0.999953 | 453 |
| 12 | 140,544 | 0.755% | 0.742% | 0.999972 | 347 |

Relative RMS uses the original run's RMS as denominator, with local means removed in both the difference and reference for the centered statistic. The expanded run uses the same seeds but has measurable differences in the refined noise, beyond a constant shift of the white-noise mean. MUSIC reports Fourier replacement of the coarse modes on its refined patches. Geometry and OpenMP thread count both changed between the two runs, so the separate contributions remain unmeasured. For a matched-geometry cosmology comparison, reuse verified noise caches on the same patch hierarchy before applying model-specific density and velocity transfers. Field convergence and phase coherence after convolution remain to be measured.

## Hydro readiness is not established

The geometry audit reports one level-11 raw-array cell with gas density contrast `delta_b <= -1` (minimum −1.10175) and 88 at level 12 (minimum −1.39942). The generation marker covers only the listed generation and audit steps. A separate lagRamses run subsequently measured the density correction on the actual AMR hierarchy and completed one main step. See the [initialization test](../lcdm_g434_density_reader_1595548/README.md) for those results and the limits on using this realization in a full hydro calculation.

The parent-normalized transfer functions also differ from an independently recomputed CAMB reference in the high-k base-grid bands by approximately 1.9% in density power and 3.3% in velocity power. This follows from the chosen parent normalization and growth conventions; it is a separate modeling uncertainty. [Reference calculation](../lcdm_base_camb_spectra_1578580/README.md)

### Particle sampling within the rotation-curve radii

The halo inventory accepts `--science-radius-kpc` followed by the physical radii measured by the force reader. For each radius it reports the number of finest and coarser CDM particles, the coarse fraction of the enclosed CDM mass, the actual number of stellar particles, and their mass-weighted effective number \((\sum_i m_i)^2/\sum_i m_i^2\). A radius containing no CDM has an undefined contamination fraction. A radius containing no stars has an undefined effective stellar count. These are cumulative spheres in the same periodic box frame and use the same centre as the \(R_{200c}\) count. They measure mass sampling and contamination separately from the force sampled in the disc plane. Gas resolution must be checked from the mesh; no halo particle count establishes force convergence. [Particle inventory](../../tools/lcdm_zoom_halo_particles.py)

### Numerical precision for an acceleration feature

The [paired force tool](../../tools/rar_zoom_force_convergence.py) now
computes local curvature in log acceleration versus log radius at each
height. Use the same ordered physical radii in both models. At the 3.16 Mpc model distance use
12.8375, 14.8125 and 16.7875 kpc for the [NGC 2403 pilot](../rar_pilot_local_contrasts_20261203/README.md)
triplet (13, 15 and 17 kpc at 3.2 Mpc). The published pilot interpolates
speeds on the native grid before taking logarithms. Direct force samples
at those radii can differ from that interpolation. The tool uses strides of 1, 2 and 4 in a longer list. A nonpositive
median inward force invalidates that window without joining across it.

```sh
python provenance/tools/rar_zoom_force_convergence.py Q_COARSE.json Q_FINE.json NEW.json --control HALO_COARSE.json HALO_FINE.json
```

Inspect all four primary minus control combinations. A common drift can
cancel when comparing only equal resolutions. The sign flag treats gaps
within 1e-13 dex of zero as unresolved. The separate coverage flag checks
whether the maximum sampled cell width decreased at all three radii in
both models and whether all samples avoided the centre leaf. Neither
flag establishes a continuum limit. Verify physical source matching,
disc registration and the gravity models separately. The absolute
weighted shift sums the magnitudes of the three contributions to a
resolution change before cancellation.

For an error budget, suppose each of six log accelerations has absolute
error at most ε dex. The central weight is one and the two negative
weights sum to minus one, so each contrast can shift by 2ε. The sign of
the fine model gap D is guaranteed against these errors if ε < |D|/4.
A symmetric fractional force bound below 1 − 10^(−|D|/4) suffices.
The rounded pilot predictions at stellar M/L 0.5 give D = 0.00451 −
0.00244 = 0.00207 dex. This corresponds to a sufficient per-point
precision of about 0.119 per cent under arbitrary error signs. Smooth
correlated errors can cancel. The pilot uses a spherical NFW control.
Its budget is illustrative and must be recomputed for evolved galaxies.
Two resolutions alone cannot bound the true error. Observational errors
and astrophysical scatter require separate treatment.
