# Group 434 ΛCDM gas initialization on the AMR grid

Grammar job `1595548` completed with exit code `0:0` in 19 min 16 s on `grammar008`. The eight MPI ranks read gas and CDM from the [two-fluid level-12 MUSIC initial conditions](../lcdm_g434_multifluid_l12_1594575/README.md) at redshift 49. The calculation used the density diagnostic in lagRamses revision `632d466645a66dabb79f8349cd7a8b0224cbeefa`. It used the Newtonian FFTW base solver and fine-level multigrid, with cooling, enrichment and stellar and AGN feedback disabled for this initialization test. [Effective namelist](effective.nml) · [Slurm accounting](slurm_accounting.txt) · [Raw log](run.log)

## Final initialization pass

The floor was 0.0156513333 in units of the background total matter density, or 10% of the background baryon density. The code applies the floor to positive subthreshold densities as well as to nonpositive ones. The initial mesh counts refer to the hierarchy reported before time evolution. [Per-level floor log](density_floor_final_pass.txt)

| Level | Initial AMR grids | Pre-floor minimum in code units | Active cells floored | Leaf cells floored |
| ---: | ---: | ---: | ---: | ---: |
| 8 | 2,097,152 | 0.0409803 | 0 | 0 |
| 9 | 34,953 | 0.0517358 | 0 | 0 |
| 10 | 157,866 | 0.0286710 | 0 | 0 |
| 11 | 884,114 | −0.0159254 | 7 | 4 |
| 12 | 5,759,525 | −0.0625139 | 262 | 262 |

At level 12, the 262 cells account for 5.69 cells per million among 46,076,200 initial leaves.

### CDM masses on the initial mesh

The GRAFIC hydro reader assigns one CDM particle to each initial leaf. At level `l` the particle mass in box units is `(1 − Ωb/Ωm) / 8^l`. Each oct contains eight cells, and one child oct refines one parent cell. The initial count in a mass class is therefore eight times the oct count at the birth level minus the oct count one level finer. We used the mesh block immediately before time integration in the point-trace run. [Output log](run.log) · [Particle initialization at the solver revision](https://github.com/kjhan0606/LagRamses/blob/632d466645a66dabb79f8349cd7a8b0224cbeefa/patch/lagRamses/init_part.f90#L529)

| Birth level | Mass in units of the finest CDM mass | Expected particles from the initial leaves |
| ---: | ---: | ---: |
| 8 | 4,096 | 16,742,263 |
| 9 | 512 | 121,758 |
| 10 | 64 | 378,814 |
| 11 | 8 | 1,313,387 |
| 12 | 1 | 46,076,200 |

The five counts sum to 64,632,422, exactly the independently logged sum over eight MPI ranks. Weighting by particle mass recovers the CDM mass of the periodic box. Level 12 accounts for 71.29% of the initial particles and 0.06705% of the box CDM mass. These are initial counts inferred from the mesh and the seeding prescription. The eight-rank log supplies a direct count only for the total.

The point-trace MUSIC mask marks 43,848,568 finest lattice cells. Even if every marked cell hosted a finest particle, at least 2,227,632 finest particle origins lay outside the marked set before applying the initial displacements. This bound follows from the two counts and requires no assumption about which cells overlap. It describes the extra extent of the initialized fine population. Measuring coarse-particle contamination in the formed halo requires particle positions and masses inside its measured virial radius. [Point-trace and expanded mask counts](../lcdm_g434_enclosing_audit_1596320/README.md)

### Mass added on the initial leaves

At least **177 of the 266** corrected leaves had positive input density below the floor. At least one level-12 leaf had negative density. Its pre-floor density corresponds to the minimum contrast in the entire level-12 input, −1.3994161. Moving that leaf from −0.3994161 to 0.1 times the mean baryon density adds about half the mean baryon mass of one finest cell. [AMR log](density_floor_final_pass.txt) · [Raw density census](../lcdm_g434_ic_scalars_1595547/summary.json)

| Level | Floored leaves | Possible nonpositive leaves | At least this many positive leaves floored | Lower to upper added gas mass (solar masses, rounded outward) |
| ---: | ---: | ---: | ---: | ---: |
| 11 | 4 | 0–1 | 3 | 0–18,454 |
| 12 | 262 | 1–88 | 174 | 2,295–282,031 |
| **Total** | **266** | **1–89** | **177** | **2,295–300,484** |

The two jobs verified the same input density files. On each axis we checked the pinned reader's integer lookup for every possible pair of sibling cell centres using the original GRAFIC headers. Every in-bounds oct samples distinct indices and the log contains no out-of-bounds warning. The active grid list contains each rank's owned grids. Thus each raw nonpositive value can contribute to at most one leaf on its level. If a level has `L` floored leaves, `N` nonpositive raw values and raw minimum density `m < 0`, the density deficits sum to at most `L × floor + min(L,N) × |m|`. Multiplication by the cell volume and density unit gives the mass bound. At level 12 all cells are leaves, so the correction at the logged minimum also supplies a lower bound. The level-11 minimum could lie in a refined parent. Run `python3 provenance/tools/lcdm_g434_point_floor_bounds.py` from the repository root to reproduce the table. [Audit code](../../tools/lcdm_g434_point_floor_bounds.py) · [Archived GRAFIC headers](point_density_headers.txt)

The executable compiled `patch/cuRamses/units.f90`, which uses 3.08 × 10²⁴ cm per Mpc. The earlier report used 3.0856776 × 10²⁴ from a different units module. Matching the solver changes the older count-times-minimum upper bound from 634,703 to about 631,206 solar masses. The further reduction to 300,484 comes from the bound on the number of nonpositive inputs. All limits here concern the direct correction in the original point-trace realization at redshift 49. Its location relative to the forming galaxy, the dynamical effect, and the correction on the expanded zoom region require separate measurements. [Compiled units](../../../patch/cuRamses/units.f90) · [Expanded-region input audit](../lcdm_g434_enclosing_audit_1596320/README.md)

### Separated conservation diagnostics for future runs

The [initialization source](../../../patch/lagRamses/init_flow_fine.f90) now adds a `RAR_IC_DENSITY_DETAIL` record under the existing `RAR_IC_DENSITY_DIAGNOSTICS=1` setting. It counts finite nonpositive and nonfinite pre-floor densities separately for all active cells and for unrefined leaves. For finite cells below the floor it sums the difference between the floor and the input density, multiplied by the local cell volume in code units. The leaf-only sum excludes refined parents. The existing `RAR_IC_DENSITY` record and the assignments to density and pressure retain their formats and operations, respectively.

The modified source compiled against the archived modules with the same Intel MPI/OpenMP, FFTW, and hydro flags. A synthetic fixture used the actual diagnostic statements with one serial process and two MPI ranks. It verified the treatment of zero, negative, positive subthreshold, and nonfinite densities, the exclusion of parents from the leaf sum, and the finite cells' original floor assignment. A temporary development binary linked with the archived solver objects and the new initialization object (SHA-256 ca3ed621230ad37ad8bd08b3edaa92269fbc44df67f5f13d2fd6a056094e4edd). The original reader results and executable are preserved. Direct measurement of the added mass requires the detailed diagnostics.

## First time step and output

The run advanced through eight finest-grid substeps and ended at the first recorded main step, with scale factor 0.02216 (redshift about 44.1). The terminal log reports 6,936,111 grids at level 12, 20.4% more than at initialization, even with `ic_refmap_fixed=.true.`. The configuration preserves the input refinement map but does not hold all grid counts fixed. The level-8 FFT completed and there were no fine multigrid failure messages. All 18 NaN diagnostic lines report zero counts in every field. The diagnostic ran with no snapshots or backups. This is a successful short initialization test of the specified ΛCDM case. It leaves the evolved halo, gas thermodynamics with cooling and feedback, and force convergence at the observed radii untested.

The effective namelist on the cluster is `/gpfs/kjhan/RAR_QUMOND/runs/lcdm_g434_l12_density_reader_1595548/effective.nml`. The cluster retains the executable referenced by [input checksums](inputs.sha256). The archive preserves the effective settings, logs and manifests. No raw RAMSES outputs were available for cleanup.

## Why the grid count increases with the fixed input map

In solver revision `632d466`, the fixed-map branch of `poisson_refine` flags parent cells that already have a child grid (`son > 0`). The density-based map is bypassed. In the same revision, `flag_fine` still applies the proper-nesting buffer, adds the flags from `poisson_refine`, and runs `smooth_fine` another `nexpand` times. Here `nexpand=1`. The extra pass considers the neighbors of flagged cells, including the newly preserved parents. The next refinement pass may create their children. This explains how the fixed-map mode allows growth without a new density threshold or a fresh read of the initial map. The aggregate log has no per-flag provenance, so it cannot attribute the observed increase to a particular buffer or identify the newly refined positions.

| Level | Grids before the step | Grids at the first main step | Change |
| ---: | ---: | ---: | ---: |
| 8 | 2,097,152 | 2,097,152 | 0 |
| 9 | 34,953 | 43,246 | +8,293 |
| 10 | 157,866 | 181,861 | +23,995 |
| 11 | 884,114 | 1,045,805 | +161,691 |
| 12 | 5,759,525 | 6,936,111 | +1,176,586 |

The global count over levels 8–12 rose from 8,933,610 to 10,304,175 (+15.34%). The `RAR_AMR_MAP` counters are local to MPI rank 0. They should not be compared as raw totals against `Level ... has ... grids` or the GRAFIC rectangle counts. The maximum resident memory reported by Slurm for a solver task was 6,971,376 KiB. Neither that value nor the aggregate grid count measures the spatial coverage of the finest particles. For a production zoom, assess both grid capacity per rank and the spatial overlap of the refinement region with fine and coarse particles in a saved state. The earlier [Group 205 spatial audit](../../zoom_group205_multifluid_preparation_2026-11-10.md) establishes a method for this check.

## Follow-up snapshot for particle coverage

The [Group 434 spatial inventory](../../tools/lcdm_g434_spatial_refinement.py) stages the checksummed log from 1595548 and checks each of the five predicted mass counts against saved CDM particles. It locates particles in the current mesh and reports a five-by-five table of birth level and current spatial level. It also compares the saved particle integration level with the current spatial level for the finest mass. Refined parent cells and child octs must have identical coordinates in the two consecutive levels' representations. A missing child could otherwise cause particles in the refined region to be assigned to a coarser grid. The [regression](../../tools/test_g434_spatial_refinement.py) reproduces the log counts, recovers a prescribed spatial distribution on a synthetic grid, and detects missing or misplaced octs, incorrect mass families, and non-CDM rows. The Group 434 snapshot for the spatial measurement awaits submission approval.

The proposed run repeats the no-cooling, no-feedback fixed-map setup for a single HDF5 output at `aout=0.022` (redshift 44.45), with exact epoch matching and periodic snapshots and backups disabled. The slight difference from the first-step scale factor 0.02216 in job 1595548 makes this a nearby epoch rather than a step-for-step reproduction. The follow-up measures occupancy of the finest spatial mesh before the target halo forms. The one-million-particle count within the evolved halo and the low-resolution mass fraction inside its virial radius are separate measurements.

The two archived group 205 outputs from the same solver build occupy 7.00 and 10.24 GB and contain 3.55 and 5.71 million grids, respectively, and 23.51 million particles each. Scaling each size by the larger of the group 434 to group 205 grid ratio and particle ratio gives 20.9–28.1 GB for one output, using 10.60 million grids including the coarse levels and 64.63 million particles. The script checks the 48 GiB output budget after writing. The exact size depends on mesh growth and the HDF5 fields written. The workspace reported approximately 62 TiB free at this review.

The [Slurm script](../../tools/lcdm_g434_l12_density_reader.sbatch) adds an opt-in `--coverage FULL_GIT_REVISION` mode. Request eight CPUs, 256 GiB and one hour on Grammar. The job verifies the script and analysis revision, pins the same solver binary as 1595548 and writes the effective settings to `/gpfs/kjhan/RAR_QUMOND/runs/lcdm_g434_l12_coverage_JOBID/effective.nml`. It verifies exactly one complete snapshot at the required expansion factor, then runs the spatial inventory in the same allocation. `nstepmax=8` bounds the run if it does not reach the target epoch. A configuration check reproduced the original no-output namelist byte for byte and confirmed that coverage changes only the stopping and output settings. The new calculation awaits submission approval.

## No-output reader for the expanded region

The same script accepts `--enclosing FULL_GIT_REVISION POSTPROCESS_JOB_ID` for a separate comparison with the fields from Grammar job 1596136. It requires the [read-only initial-condition audit](../../tools/lcdm_g434_enclosing_postprocess.sbatch) to complete for that exact source. It verifies the audit artifacts, matches the recorded initial-condition directory, and checks all 60 GRAFIC inputs against the audit's checksum manifest. The new execution records the selected source and writes its effective settings in a separate job directory.

This mode retains the eight-rank Newtonian hydro initialization used in 1595548, with `nstepmax=0`, `noutput=1` and an inaccessible scheduled endpoint of `aout=1.1`. The periodic output and backup counters retain their large disabled-test values. It expects zero RAMSES dumps and records the final per-level density floor counts, FFT and multigrid convergence, and nonfinite-field checks. It may perform the first coarse step. Comparing it with 1595548 will show how expanding the initial mask changes the reader's density corrections and initial hierarchy. A shell fixture ran both paths with a substituted executable, obtained identical namelists, and verified rejection of a changed IC file, invalid revision, and wrong source job. The simulation and its comparison remain pending.

### Expanded-region reader with detailed density accounting

Use `--enclosing-detail FULL_GIT_REVISION 1596320` in the same runner to select the isolated full build at `/home/kjhan/BackUP/rar/build/rar_ic_density_detail_cf884fa`. It uses solver revision `cf884fa669782cf38b48424d0c011dd8ea7315df` and executable SHA-256 `1a8ce92bd0cc8197b5937c3f2cbf753a7aac9dd0d7fccf3703e8edb56e1b02f5`. The source, build manifest, executable, linked libraries and read-only IC audit were verified from Grammar. The runner stages the same effective settings under `/gpfs/kjhan/RAR_QUMOND/runs/lcdm_g434_l12_enclosing_detail_JOBID`. It requests eight MPI ranks, 256 GiB and one hour. It keeps `noutput=1`, `aout=1.1`, `tout=1.0d100`, and `foutput=fbackup=1000000000`, with zero planned snapshots. About 64 TiB of project filesystem space was available at preflight.

The [summary tool](../../tools/lcdm_g434_density_floor_summary.py) checks the paired density records for each initialization pass. It reports the last pass at each level and sums only leaf corrections across levels. It converts code mass to solar masses using the unit-box cosmology recorded in the log and the density and length units in the compiled cuRamses patch. Nonfinite densities at any pass produce a saved error summary and a failed job. Legacy mode gives upper bounds from the reported minima and counts. The detailed mode provides the measured finite-density correction.

An isolated shell fixture used synthetic Slurm output to exercise both expanded-region modes. The effective namelists match the archive byte for byte, the compact output manifests verify, and both paths retain zero snapshots in the fixture. This confirms the runner and parser wiring. The actual Group 434 initialization and measured correction await submission approval.

### Original thermal operator on the expanded region

The optional `--enclosing-thermal FULL_GIT_REVISION 1596320` mode uses the same input hashes, mesh, time bound and zero-snapshot policy as `--enclosing-detail`, with a solver that also records thermal source totals. It enables the original equilibrium cooling and heating operator, with `cooling_varmax=4`, the default UV branch selected by `haardt_madau=.true.`, `J21=0`, and the code default reionization redshift of 8.5. In this source, the flag retains the cooling module's default Courty selection. The start at redshift 49 is before reionization. [Temperature initialization](../../../patch/lagRamses/init_time.kjhan.f90) · [UV and cooling defaults](../../../patch/cuRamses/cooling_module.f90)

The summary requires the initial cooling model, a finite positive initial \(T/\mu\) in kelvin, a coarse-step cooling-table update, and the level energy records. The run keeps metal enrichment, star formation, sinks, dust and ray tracing inactive. It uses eight MPI ranks and 256 GiB for at most one hour and saves its effective namelist under `/gpfs/kjhan/RAR_QUMOND/runs/lcdm_g434_l12_enclosing_thermal_JOBID/`. The thermal operator can change the initialized temperature and the first-step evolution, so the comparison tests their combined effect. The spatial distribution of gas temperature requires separate measurement.

`RAR_COOLING_LEVEL_SUMMARY=1` records one MPI-reduced line per AMR cooling call. It sums the positive and negative effective thermal source increments separately and measures the signed change in the stored cell energy at the update. Each term includes only active leaf cells and is weighted by their volume. Positive and negative source increments are net per-cell rates integrated over the update. They do not resolve individual heating and cooling processes in a cell. The difference between the committed energy and the net source also includes effects of the operator's temperature clipping. Counts refer to updates and may include the same leaf at multiple substeps. The parser uses each call's runtime energy unit to sum in erg. A missing budget or nonfinite update fails the thermal check. [Thermal source diagnostics](../../../patch/cuRamses/cooling_fine.kjhan.f90)

The thermal solver is staged at `/home/kjhan/BackUP/rar/build/rar_cooling_level_d6a7f13` with revision `d6a7f13f5b843422a20b01a9d836114fb86b0752` and executable SHA-256 `1c0899fa6fd11c1c26b78f0e3965c08e45c33d7f555968a17c4113d9b22c76fe`. The archived solver relink reproduced its checksum exactly before replacing the compiled cooling object. Grammar verified the new payload, recorded source and dynamic libraries. Synthetic reductions recovered the known energies with two MPI ranks and two OpenMP threads. The parser recovered the expected erg totals and rejected missing and nonfinite summaries. The thermal run awaits submission approval.

### Scope of the stellar and AGN evidence

The archived [native BH and stellar test](../rar_native_sink_1279535/README.md) exercised thermal and jet feedback, chemical enrichment, cooling and heating, and a seeded BH in a serial, periodic, noncosmological two-level calculation, with dust and ray tracing disabled. The audited synchronized QUMOND path explicitly rejects cosmology, more than one MPI rank, remapping and subcycling across the two levels. Its success therefore supports that fixed-mesh component test. The zoom requires a separately validated cosmological coupling and source ledger under MPI and AMR. [QUMOND admission checks](../../../patch/lagRamses/poisson_commons.f90)

The current native sink-creation path selects Jeans-unstable leaf cells using gas and local stellar density thresholds, exclusion around existing sinks, and a seed-mass cap. The archived test supplied a seed via `ic_sink` with `create_sinks=.false.` and a deliberately high stellar efficiency. The eventual cosmological comparison needs a declared seed and accretion prescription, physical star-formation settings, a checksummed stellar yield/DTD/history set, and matched choices in ΛCDM and QUMOND. [Sink formation](../../../patch/lagRamses/sink_particle.kjhan.f90) · [Archived effective namelist](../rar_native_sink_1279535/on_run/effective.nml)
