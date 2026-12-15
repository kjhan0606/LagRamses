# Early power beyond the initial gas modes

The gas acquires density structure beyond the cutoff of the initial field. The effect appears in the QUMOND minus Newtonian difference during a short calculation with identical baryons, pressure, initial velocity, and expansion. A calculation of the initial acceleration predicts most of the Fourier pattern. The short wavelength amplitudes still depend on numerical resolution. The measurements concern a single random realization in an adiabatic box. No dark matter is present in the Newtonian gas control. The comparison does not measure a galaxy RAR, constrain feedback, or exclude ΛCDM.

## Endpoints and controls

[Grammar 1760189](audit/job.sbatch) reads the two endpoints of the [paired gas calculations](../dense_audit_1759401/README.md). It checks all AMR leaf addresses, integrates the eight children of each refined cell, and recovers the stored 16³ means from the base densities. The matched pairs use base grids of 32³ and 64³ with a fixed refinement covering the central quarter of each side. The common volume averages for the new Fourier analysis have 32³ cells. The 68th update ends at z = 46.887330 after 8.24636 Myr. Only the stored endpoints retain the spatial information needed for the shorter wavelengths. The interpolated measurements at z = 47 on 16³ averages in the earlier analysis have a different clock and smoothing window.

Let D denote the complex Fourier vector of the final QUMOND density contrast minus the final Newtonian gas contrast. The Fourier transform divides by the number of cells. Rows use both signs inside a spherical band excluding the Nyquist planes. The dense transfer and the 64³ base mesh give the reference. The relative distance divides the norm of a vector difference by the reference norm. The reference uses the same analysis window in every comparison.

| Mode length | Signed modes | Norm of D | Grid distance | Transfer distance | Leading prediction distance | Cosine with prediction |
|---|---:|---:|---:|---:|---:|---:|
| (0,7] | 1,418 | 2.15610 × 10⁻⁵ | 0.684% | 2.83% | 4.63% | 0.999996 |
| (7,10] | 2,750 | 8.81531 × 10⁻⁷ | 15.43% | 8.32% | 7.47% | 0.998272 |
| (10,15] | 9,978 | 5.49975 × 10⁻⁷ | 39.63% | 11.99% | 24.01% | 0.972969 |
| (7,15] | 12,728 | 1.03902 × 10⁻⁶ | 24.73% | 9.50% | 14.20% | 0.991208 |

The last row pools the preceding two bands. At 64³ the initial norm in the pooled band is 1.79 × 10⁻¹². The final Newtonian gas contrast in the same band has norm 4.32 × 10⁻⁸. Finite resolution, truncation errors, and ordinary gas dynamics can all produce power outside the initial band. The transfer comparison changes the entire input table at fixed cutoff, including changes in integration settings. Two grids alone cannot establish the continuum limit.

## Independent prediction and checks

With common velocity, expansion, and thermodynamics, the difference in the first proper time derivatives of the two gas contrasts vanishes at the start. The leading density difference over a short interval Δt is minus Δt²/2 times the physical divergence of (1 + δ_initial) times the QUMOND minus Newtonian acceleration. The prediction follows by differentiating mass conservation and subtracting the initial Euler equations. Pressure and advection cancel at that instant. The calculation uses no fit to evolved fields. Later changes in density, advection, gravity, and expansion are outside the approximation.

The solver recovers the band-limited initial density from the 64³ cell averages, applies the Newtonian Poisson operator, projects the extra QUMOND flux longitudinally with zero external field, and computes the mass-weighted divergence. Each periodic transform omits the constant potential and Nyquist planes. The measured modes receive the 32³ cell window. The difference between 64³ and 128³ prediction grids in the pooled band is 0.585% of the latter norm. This numerical comparison concerns the initial prediction alone.

## Restoring the short waves

Grammar 1760211 added the signed density and velocity modes with 7 < |j| ≤ 15 at the same primordial phases. Removing the extension before output reproduces the original low-frequency GRAFIC fields exactly at stored precision. Grammar array 1760232 tasks 2 and 3 evolved the gas on the 32³ base mesh. Grammar 1760239 ran [46 tests](extension/tests.log) and checked the two gas histories, initial conditions, solver convergence, thermal signs, and time sampling. In the added band the initial change has norm 1.55050 × 10⁻⁸ on the common mesh. Restoring the input modes changes D by 0.08238% of the extended norm on the 32³ base mesh. The corresponding 64³ pair and its audit 1760240 belong to a separate calculation. No result for the finer extended pair enters this record.

## Reproduction

[Grammar 1760315](replay/job.sbatch) uses full complex transforms to reproduce 16 amplitude rows, 32 vector comparisons, and four comparisons with the extra modes. Run `sha256sum -c archive.sha256` from the archive root. Copy the contents of replay into a fresh directory and leave out shells.csv, gas_modes.pdf, and gas_modes.png. Run `python3 paired_mode_reference.py` and `python3 paired_mode_plot.py` in that directory with NumPy and Matplotlib on a compute node. The replay begins with reconstructed base cell averages. The initial plot in 1760300 left two low values outside the vertical scale. The replacement includes a range check. In 1760313 two ratios from nearly identical inputs failed a strict comparison after changing the order of subtraction and division by the mean. The [replay](replay/replay.log) now checks both orders. The maximum absolute change in the response numerator is below 1.9 × 10⁻¹⁹ while the measured upper bound is 1.21 × 10⁻¹⁷. The original order reproduces all ratios under the original tolerance. The raw simulations and leaves for direct checks are on Grammar under `/gpfs/kjhan/RAR_QUMOND`.

[Figure](replay/gas_modes.pdf) · [Amplitudes](replay/amplitudes.csv) · [Vector comparisons](replay/contrasts.csv) · [Cutoff change](replay/endpoint.csv) · [Reproduction log](replay/replay.log)
