# Native AMR continuum force measurement

This implements the already reviewed bundle-2 continuous-source accuracy
measurement, after discrete solver recovery and actual field publication.
It does not introduce a new gravity model or replace the native AMR solve by
a uniform auxiliary grid. Source bd96237 adds an optional first-epoch check,
RAR_QUMOND_COMPOSITE_CONTINUUM=1, using only private work arrays.

For k=2*pi/L choose phi_N=cos(k*x)/k. The analytic continuum source is
Laplacian(phi_N)=-k*cos(k*x), and the internal Newtonian force is
(sin(k*x),0,0). A constant transverse external field (0,1,0), with test a0=1,
keeps |g_N+g_ext|=sqrt(1+sin(k*x)^2) strictly nonzero and nu smooth. For simple
nu=0.5*(1+sqrt(1+4/|g_N+g_ext|)), the exact internal QUMOND force is
(nu*sin(k*x),0,0). Transverse external flux varies only in x, so contributes no
y divergence. This internal periodic force has zero mean. The final internal
force excludes the externally imposed constant field, matching the declared
solver convention. Gauge and sampled source means are explicitly removed;
the raw removed source mean is recorded, not assumed to vanish discretely.

Newtonian RHS comes from the analytic continuum Laplacian, not application of
the tested discrete operator to the exact potential. The native solver obtains
phi_N, the native shared-face nonlinear operator forms the phantom source,
and the second native solver obtains phi_Q. Volume-weighted relative L2 errors
measure Newtonian potential and all three force components against the exact
solution. Both recomputed true solver residuals must remain <=1e-9. This
checks spatial truncation and interface/force errors beyond algebraic inverse
recovery. It is one smooth planar periodic problem, not a general accuracy
certificate, compact galaxy source, particle coupling or evolving cosmology.

Grammar build1275694 uses numerical source bd96237. Dependent runs1275695 and
1275696 use base/fine levels5/6 and6/7 on the same fixed spherical refinement
region. They retain the audited three-case/two-dump schedule and2GiB reserve.
Audit1275697 requires identical source commits and a factor-two grid refinement,
records the measured convergence orders and rejects any nondecreasing N
potential, N-force or Q-force error. No expected order is imposed after seeing
results. Build1275694 completed in2m56s. Runs1275695/1275696 completed in27s and5m38s; audit1275697 completed in3s and its artifact hashes verify. Results are preserved in rar_qumond_continuum_result_1275697.json. Newtonian potential error falls from0.002851653932501536 to0.0007214345089258321 (order1.9828585721819882). Newtonian force error falls from0.004071054614169876 to0.001188002584860397 (order1.7768646005429802); QUMOND force error falls from0.004221944263135009 to0.001213085630521615 (order1.7992261402986598). Both-stage residuals remain below1e-9. Removed sampled RHS means are-5.959026591665589e-4 and-1.227194682134356e-4. These finite quadrature corrections are explicitly reported and decrease with refinement.

The earlier high-resolution publication run1275682 and audits1275684/1275685
have completed:425832 leaves,1286316 subfaces, N/Q residuals
9.877107017517772e-10 /9.945689120029024e-10. Independent phantom/force relative
differences2.7547590937258042e-15 /4.816368384189864e-17. Both saved outputs retain
zero gas momentum, unchanged energy to1.13e-16 relative, and covered-cell
restriction to8.89e-16 absolute. Both audit artifact manifests verify. Those
results establish discrete publication at higher resolution, not continuum
convergence; the current analytic-source measurement addresses that gap.

Independent publication verifiers1275698 and1275699 pass at both resolutions after the optional private-array continuum check. The high-resolution publication results are identical to previous1275684; history/default-off audit1275700 also passes. All inspected artifact manifests verify. This closes this smooth continuum measurement within the reviewed spatial bundle. Compact disc/galaxy forces, physical boundary effects, particle coupling and evolving hierarchy support remain open; no production or full-project completion is claimed.

## Cosmological source normalization checked on 3 December

At revision `e6bef98`, the fixed two-level solver used a Poisson coefficient of 4π in code units. Its activation guard rejected cosmology. The ordinary cosmological path uses a different coefficient, P(a) = 3 Ωₘ a / 2 for the selected baryon-only matter content and Λ background. In supercomoving units a constant physical MOND acceleration gives a₀,code = a₀,phys × unit_t² / unit_l, proportional to a³. Two archived uniform-grid initializations with the same executable (`fd43ea8`) recorded both quantities before the second Poisson solve.

| Initial redshift | Grammar calculation | Initial a | Logged P(a) | Logged a₀,code |
| ---: | ---: | ---: | ---: | ---: |
| 49 | 1260251, audited by 1260255 | 0.02 | 0.0014790509311 | 0.00017558193553 |
| 19 | 1259930 | 0.05 | 0.0036976274654 | 0.0027434680493 |

The measured ratios are 2.50000009 and 15.62500175, as expected from the scale-factor ratio 2.5. The checks concern source coefficients. Both historical namelists set `boxlen=25`; the later GRAFIC coordinate audit selected a unit code box for physical force comparisons. For an evolving zoom, both Poisson stages and the conversion of the MOND flux divergence to density must use the coefficient at the source epoch. Substituting 4π for P(a) at z=49 in the Newtonian stage alone would multiply its density-to-potential normalization by about 8,496. The activation guard at revision `e6bef98` prevented that substitution. The two logged coefficients do not test multilevel forces or their time integration. [Cosmological prefactor](../patch/cuRamses/dark_energy_commons.f90) · [Native composite solve](../patch/lagRamses/qumond_composite_runtime.f90) · [Activation guard](../patch/lagRamses/poisson_commons.f90)

The source records are in `/gpfs/kjhan/RAR_QUMOND/runs/qb_n256_z49_reader_1260251/run.log` and `/gpfs/kjhan/RAR_QUMOND/runs/qbr_20261103_006/run.log`. The DDO 52 snapshot-source comparison uses 4π only for its noncosmological periodic box. [Static source reconstruction](results/ddo52_disc_map_20261203/README.md#prospective-force-and-feature-measurements)

## Forces on each side of a refinement boundary at two fixed epochs

The native two-level solver now obtains the Poisson coefficient at the source epoch from `cosmo_poisson_fourpi` and converts the physical MOND and external accelerations with the RAMSES unit routine. The same coefficient enters the Newtonian source, the conversion of MOND flux divergence to phantom density, and the second Poisson source. The field routine acts on a prescribed density. The RAMSES evolution guard still excludes cosmology on this composite path. [Field routine](../patch/lagRamses/qumond_composite_runtime.f90) · [Activation conditions](../patch/lagRamses/poisson_commons.f90)

The regression prescribes identical cell averages of 1 − 0.5 cos(kx + 0.37) at z = 49 and 19, with k = 2π in a unit periodic box. The matter density parameter is 0.0493017, h = 0.6736, and the comoving length unit is 25 h⁻¹ Mpc. A uniform transverse Newtonian external field of 0.5 a₀ keeps the interpolation function smooth. The exact Newtonian internal force is gₓ = P(a) sin(kx + 0.37)/(2k). The exact internal QUMOND force is ν(√[gₓ² + (0.5 a₀,code)²]/a₀,code) gₓ, with zero transverse components. This analytic prediction follows from planar symmetry. Both numerical forces come from solving on the native octree. [Regression source](../tests/test_qumond_fixed_epoch.f90)

One quarter of the box, x < 0.5 and y < 0.5, is refined by a factor of two. Each leaf sharing any coarse–fine face enters the column for its own level, including across the periodic seams. The interior column includes all remaining leaves. Entries give the volume-weighted relative L2 error in the three-component QUMOND force, normalized by the exact force in that same region.

| Redshift | Base/fine cells per axis | Leaves | Coarse side | Fine side | Interior |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 49 | 8/16 | 1,408 | 9.19% | 8.84% | 6.67% |
| 49 | 16/32 | 11,264 | 4.55% | 4.04% | 1.76% |
| 19 | 8/16 | 1,408 | 9.24% | 8.63% | 6.78% |
| 19 | 16/32 | 11,264 | 4.17% | 4.00% | 1.71% |

On the finer mesh, the Newtonian force errors are 4.12%, 3.93% and 1.70% at both epochs. The largest recomputed Poisson residual over both stages and resolutions is 9.89 × 10⁻¹⁰ or less. Applying the native Laplacian to the difference between the QUMOND and Newtonian potentials recovers the phantom density to a relative error below 2.64 × 10⁻⁹. A repeat at the same epoch takes zero solver iterations. An isolated box with the same accelerations and a density rescaled by P(a)/(4π) reproduces both potentials within the test tolerance of 10⁻⁷. Restoring the old constant 4π in a temporary executable makes the epoch-coefficient test fail.

These measurements use a static two-level mesh and one smooth prescribed wave. For a galaxy zoom, force convergence still needs to be measured at the comparison radii as the refinement boundary moves. The benchmark has no particles, hydrodynamic timestep or regridding. To reproduce it in a configured CPU build, use the same make variables as for RAMSES, build target `test_qumond_fixed_epoch` in `bin/`, and run `OMP_NUM_THREADS=1 ./test_qumond_fixed_epoch` there. The recorded run used Intel Fortran 2025.3 and the object configuration of Grammar build 1602168 with the revised field routine and unit driver.

## Publishing a frozen gas field through three AMR levels

The serial composite publication path now accepts a fixed periodic hierarchy with any number of refined levels and a maximum face-neighbour size ratio of 2:1. The cosmological branch publishes a static gas source in a unit comoving box with Ωₘ = Ωᵦ, a Λ background, and no particles. The existing runtime flags `RAR_QUMOND_STAGE_HISTORY=1` and `RAR_QUMOND_COMPOSITE_PUBLISH=1` select the field path. Both Poisson stages use the source scale factor. The solver reads the supplied gas density before any hydrodynamic floor, restricts the fields through covered cells, and restores the fields at finer-level entry. A change in scale factor invalidates restoration until the next publication. Cosmological leaf exports record the source scale factor alongside the Poisson and MOND coefficients. The frozen-source measurement uses one rank and a fixed hierarchy at two specified epochs. [Runtime selection](../patch/lagRamses/poisson_commons.f90) · [Field publication](../patch/lagRamses/qumond_composite_runtime.f90)

The regression uses the native RAMSES arrays and the same history, publication and restoration routines called by the AMR step. A compact planar density perturbation crosses the two refinement boundaries. In a unit box the Newtonian force is P(a)s(x), where s(x) = A sin(πu)[1 + cos(πu)] for |u| < 1 and zero elsewhere. Here u is the periodic displacement from x = 0.375 divided by 0.25, and A = 0.4 × 0.25/(2π). The density in each leaf is one minus the difference between s at the two x faces divided by the leaf width. The integral of the perturbation vanishes. Odd symmetry fixes the constant in the exact periodic QUMOND force with the same transverse external field as above. The test applies the analytic force only to the error measurement.

| Base/middle/fine cells per axis | Active leaves | Redshift | Base–middle force error | Middle–fine force error |
| --- | ---: | ---: | ---: | ---: |
| 8/16/32 | 3,200 | 49 | 47.28% | 13.50% |
| 16/32/64 | 25,600 | 49 | 11.20% | 5.14% |
| 8/16/32 | 3,200 | 19 | 47.51% | 13.43% |
| 16/32/64 | 25,600 | 19 | 11.21% | 5.17% |

Each error is the volume-weighted relative L2 norm of all three force components on leaves touching either side of the specified interface. The largest relative error in recovering the Newtonian density contrast from the published potential is below 9.6 × 10⁻¹⁰. The corresponding phantom-density residual is below 2.2 × 10⁻⁹. Both source reconstructions use the native discrete Laplacian. Doubling the spatial resolution reduces the continuum force error at both interfaces. The 11% error at the outer refinement boundary on the finer mesh shows the importance of resolving the compact density structure. The test also verifies the previous epoch's potentials, restoration of the leaf fields, covered-cell averages, box mean density, and rejection of a deliberately introduced 4:1 face.

The test binary links to the production modules. Run `make check_qumond_fixed_epoch` in a configured CPU build with the same make variables used for RAMSES. The target starts a fresh process at each resolution. This software regression supplies a prescribed source at each epoch. A separate test injected a mixed matter background, a negative gas density, a changed scale factor, a changed root link and an evolution request. The production routines rejected each incompatible case. The exported field at a = 0.02 contained the correct Poisson coefficient and all 3,200 leaves. An end-to-end GRAFIC reader calculation and a time-evolved zoom require separate Slurm runs. [Regression source](../tests/test_qumond_fixed_epoch.f90)

## Memory for the composite Poisson solve

The composite solver uses restarted GMRES with a fixed linear right preconditioner. The preconditioner divides by the face diagonal and removes the volume-weighted mean. The solver stores only the Arnoldi basis and applies the preconditioner to the combined correction at the end of each cycle. The independently recomputed Poisson residual still determines convergence.

At restart length 40, the two bases formerly allocated 648 bytes per leaf. The single basis allocates 328 bytes per leaf. The archived padded baryon-only zoom reader (Grammar job 1269614) reported 2,097,152 octs at level 8 and 85,448 at level 9. The resulting 17,375,352 leaves imply a savings of 5.18 GiB per active solve. The estimate covers basis allocations. The mesh, hydrodynamic state, and other solver arrays also require memory.

The compiled fixed-epoch unit test passed at both 3,200 and 25,600 leaves. For the three-level publication at scale factors 0.02 and 0.05, all eight Newtonian and QUMOND solves took the same iteration counts as before the change. The counts ranged from 55 to 166 and therefore included restarts. All relative solve residuals were below (10^{-9}), and the measured force errors at the two refinement interfaces agreed to the printed precision. The full zoom calculation still requires a runtime and peak-memory measurement.

During mesh assembly the solver now stores each local least-squares matrix in the array reserved for the inverse, and then replaces the matrix with its inverse. The temporary cell lookup is released after face construction. Reusing the matrix storage saves 72 bytes per leaf during assembly, or 1.17 GiB for the 17,375,352-leaf reader example. The assembly and GMRES allocations peak at different stages. The fixed-epoch unit logs from both grids reproduced the previous logs byte for byte.

The mesh also counts subfaces before allocating the face arrays. Each leaf contributes three positive faces. Each positive face adjacent to four finer leaves adds three entries, and each such face consumes four distinct negative faces of finer leaves. A valid 2:1 mesh therefore needs at most 5.25 face entries per leaf. For the same reader example and the current CPU build, the face arrays reserve at most 2.38 GiB instead of 5.44 GiB. The temporary neighbor table costs 0.19 GiB while the mesh is assembled. These figures are allocation bounds. Actual peak physical memory depends on the realized mesh and the live solver arrays. Both unit grids passed the exact-size assertions and reproduced the fixed-epoch logs.

## Common-time cosmological gas evolution

The evolving composite path can now accept adiabatic monatomic gas as the only gravitating matter on a fixed periodic cosmological hierarchy. A single supercomoving timestep covers all occupied levels. The Godunov predictor and first gravity half-step use the field of the starting gas distribution. After transport, the deepest occupied level has advanced the RAMSES clock once. Before publishing the new field, the code checks that the clock's previous scale factor equals the scale factor of the starting field. The endpoint solve uses the transported density, the new Poisson coefficient and the new conversion of physical acceleration to code units. Each leaf receives the second half-step from the endpoint field. Expanding runs with particle or thermal source operators still require the corresponding integration work.

The z=49 zoom ICs from job 1269612 store both density parameters as 0.04930169880390167. The number 0.0493017 in a double-precision baryon namelist has a relative difference of 2.43 × 10⁻⁸ from the header, exceeding the former equality tolerance. The revised check also accepts the namelist value if conversion to the GRAFIC header precision exactly reproduces the stored matter parameter. Both frozen resolutions exercise the mixed-precision input.

The [Grammar regression](tools/qumond_cosmo_step.sbatch) builds the executable from the supplied revision. It calls the ordinary RAMSES entry point with a [GRAFIC gas perturbation and verification script](../tests/check_qumond_cosmo_step.py) and [namelist](../tests/qumond_cosmo_step.nml.in). Newtonian and QUMOND runs take two full steps on levels 3, 4 and 5. A second QUMOND run takes four half steps. The test compares the clock to the Friedmann integral, checks the force and source density of each leaf at each half-step, and compares the final gas distributions at a common scale factor. The Newtonian run uses the same gas for a numerical control. The galaxy comparison requires a CDM halo in the standard model.

Grammar job 1607264 evolved 1,016 leaves from redshift 49 to 48.9371. All three integrations conserved the total gas mass to a relative precision of $8.9\times10^{-16}$. Halving the QUMOND step changed the final density by $5.27\times10^{-5}$ of the density change during the run, in a volume-weighted L2 norm. The short integration used a fixed mesh and gas as the only source. The time-step comparison leaves spatial convergence and galaxy-scale model separation open. [Measured fields, timing, solver identity and logs](results/qumond_cosmo_step_1607264/README.md)

## Gas and refinement flags at a zoom IC file boundary

The GRAFIC gas and refinement-map readers used integer truncation to locate cell centres. A cell half a grid spacing below the lower file face mapped to the first plane. In a synthetic gas-only test the old executable assigned that exterior cell a density of 1.0009765625, three nonzero momentum components and a refinement flag of one. The expected values were the background density of one, zero momentum and an unset flag. The corrected readers take the floor of the coordinate before converting to a one-based index. The split gas reader also limits each plane copy to the file footprint and reads the baryon velocity components in both supported directory layouts.

We tested the compiled `init_cosmo`, `init_flow_fine` and `init_refmap_fine` routines on a single MPI rank without advancing the gas. For each of three synthetic layouts, 24 interior and 48 exterior cells on the six faces matched the expected density, three momenta and refinement flags. A second test used the original level-8 and level-9 files from Grammar IC job 1269612 at redshift 49. The 72 selected level-9 cells passed the same comparison, including eight flagged cells. The reference reads the field records by byte offset and converts the file velocities with the input epoch, Hubble constant and box size. Relative to the previous reader, density or momentum changed in 12 of the 48 deliberately selected exterior cells. The largest change in density was 0.000340724 in units of the mean matter density.

These are selected reader cells. Their counts do not measure how many exterior cells an actual AMR run refines. The earlier unpadded test 1269610 logged level-9 cells outside the file, while the padded test 1269614 reported full file coverage. The new check does not measure an error in any published force. A field calculation still requires checking coverage on the realized hierarchy. The separate collisionless particle path is tested below.

Run `make check_grafic_zoom_reader` with the normal CPU build options. To repeat the archived-input test from the configured build directory, run the following command. The test reads the original files through temporary symlinks. [Reader test](../tests/test_grafic_zoom_reader.f90) · [Independent record comparison](../tests/check_grafic_zoom_reader.py)

```sh
python3 ../tests/check_grafic_zoom_reader.py ./test_grafic_zoom_reader \
  --archive /gpfs/kjhan/RAR_QUMOND/initial_conditions/q_z4_zoom_pad24_1269612/ics
```

## CDM particles at the Group 434 IC file boundary

The collisionless reader also assigned the first plane of a file to particles half a cell below its lower face. We exercised the native `init_cosmo` and `init_part` routines with the level-8 and level-9 files of the Group 434 ΛCDM zoom (Grammar IC job 1594575, redshift 49). We selected eight coarse and 72 fine particle origins. Of the deliberately selected 48 exterior fine particles, 12 moved and acquired a peculiar velocity when read by the previous code. The largest change in the norm of the position difference was 108.22 comoving kpc. The largest change in peculiar velocity was 27.98 km/s. These are three-dimensional initial particle differences in a reader test. They do not measure a change in the galaxy's circular speed.

The revised reader uses the same half-open cell bounds for positions, velocities and supplied IDs. Split files are copied only where the rank's cells overlap a file plane. When two levels differ in the availability of explicit displacements, each level now uses its own position data or its own velocity-derived displacement. For inputs without stored IDs the existing exterior convention gives an undisplaced particle at its lattice position, with zero peculiar velocity. Such cells lack the intended fine initial perturbations. If a live particle requires a stored Lagrangian ID outside the file, initialization stops and identifies the rank and level.

All 80 sampled masses, identities, types, positions and velocities agreed with individual GRAFIC records and the expected exterior values after the fix. Synthetic cases exercised both orderings of explicit and velocity-derived displacements across two levels, split files, and stored 64-bit IDs. A case with covered exterior cells preserved the 32 live particle IDs. A live exterior cell with a required file ID stopped initialization in both layouts. The tests passed with the optimized CPU reader and with Fortran array bounds checks on the particle reader.

For the original eight-rank initialization 1595548, the archived log records the three explicit displacement files at every level from 8 through 12. Their origins and extents are aligned with pairs of cells along every axis (offset rounding below 0.0001 cell). On this grid an oct touching the lower exterior half-cell also contains its neighbour 1.5 cells outside. The old rank-local bounds check included all eight children and would have reported the latter. The combined log contains no out-of-file warning. These records give no evidence that the boundary error or the mixed displacement handling altered that run. The independent density-floor finding still applies. [Group 434 initialization record](results/lcdm_g434_density_reader_1595548/README.md)

To repeat the Group 434 comparison, use the same build as the gas reader above. The test initializes selected particle origins on one rank without a gravity solve or time evolution. [Particle record comparison](../tests/check_grafic_zoom_particles.py)

```sh
python3 ../tests/check_grafic_zoom_particles.py ./test_grafic_zoom_reader \
  --archive /gpfs/kjhan/RAR_QUMOND/initial_conditions/lcdm_g434_multifluid_l12_1594575/ics
```

### Force residual across a coarse and fine cell pair

For the separate two-level parent test, tests/qumond_parent_force.py
records interface_residual under each all entry. Rasterize the XYZ
leaf addresses at level 5, checking unique coverage and cell centres.
Count each fine subface adjacent to a coarse leaf once, including
periodic neighbours. Equal subface areas give an area-weighted sample.
The normal points from coarse to fine. A coarse face contributes four
subfaces, and one corner leaf can contribute to several faces.

Subtract the reference acceleration averaged over the corresponding
leaf before differencing fine minus coarse. Report the signed normal
mean, normal RMS, tangential vector RMS and maximum jump in code units.
The relative RMS divides the vector jump RMS by the reference RMS
over both endpoints with subface multiplicity. A uniform offset
cancels. The existing volume-weighted diagnostic remains necessary.

Compare Newtonian, QUMOND and QUMOND minus Newtonian fields with the
same spectral reference at 32, 64 and 128 cells per axis. Newtonian
leaf averages use the analytic Fourier window. The nonlinear increment
uses block averages of the sampled longitudinal projection. The
previous_spectral comparison measures sensitivity to sampling the
nonlinear term. The uniform comparison uses the finite-volume FFT
solution. A large native residual can include source restriction and
force reconstruction errors. No jump here measures a failure of
Poisson face flux conservation directly. The parent input is a gas
perturbation, so the difference field cannot represent a CDM halo test.

The periodic slab fixture permutes the three axes and the leaf order.
A common offset gives zero jump. Injecting a normal residual of three
and a transverse residual of four recovers a vector RMS of five.
The fixture supplies no native solver accuracy measurement.
