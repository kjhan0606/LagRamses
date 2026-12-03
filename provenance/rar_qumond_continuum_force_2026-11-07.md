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

The measured ratios are 2.50000009 and 15.62500175, as expected from the scale-factor ratio 2.5. The checks concern source coefficients. Both historical namelists set `boxlen=25`; the later GRAFIC coordinate audit selected a unit code box for physical force comparisons. For an evolving zoom, both Poisson stages and the conversion of the MOND flux divergence to density must use the coefficient at the source epoch. Substituting 4π for P(a) at z=49 in the Newtonian stage alone would multiply its density-to-potential normalization by about 8,496. This is a prospective error that the current two-level guard prevents. The two logged coefficients do not test multilevel forces or their time integration. [Cosmological prefactor](../patch/cuRamses/dark_energy_commons.f90) · [Native composite solve](../patch/lagRamses/qumond_composite_runtime.f90) · [Activation guard](../patch/lagRamses/poisson_commons.f90)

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
