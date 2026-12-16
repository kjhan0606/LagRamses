# Sensitivity of the early gas response to the hydrodynamic method

## Physical question

How much of the measured QUMOND minus Newtonian density response changes with the calculation of fluxes? The two gases have identical initial baryon fields, no cold dark matter and the same prescribed expansion. A separate cold dark matter run tests the thermal update. The gas pair isolates the force law in a fixed hierarchy and gives no late time rotation curve, galaxy population, or direct comparison of the two cosmologies.

## Main measurement

Each calculation starts at z = 49 with the same 14,146 signed Fourier modes through radius 15 in a periodic 25 comoving Mpc/h box. The central quarter along each axis has one extra refinement level. Each gas takes 68 synchronous steps to z = 46.88733. The conservative solver evolves total energy without thermal replacement. No cooling, feedback, metals, dust or radiation are active. The composite Poisson solve uses the same FFT preconditioner. The largest true residual is below 1e-9. The maximum restricted mass drift is 2.23e-16 or less. No final leaf falls below the initial entropy minimum in the six runs.

For the gravity signal D, subtract the Newtonian density contrast from the QUMOND density contrast after volume averaging to a common grid of 32 cells per side. The vector contains the complex coefficients at both signs of each mode. In each band divide all distances by the norm of D for the reference local Lax–Friedrichs (LLF) run with 128 base cells per side. The table gives percentages from replay/common.csv. The first row subtracts the fine solution from the coarse solution. The other rows use 64 cells per side throughout. The extra velocity bound on the original LLF runs was inactive. Ordinary minmod reproduces the original LLF gravity vector exactly on the 64 grid.

| Left minus right | 0 < j ≤ 7 | 7 < j ≤ 15 | 10 < j ≤ 15 | Change in norm for 7 < j ≤ 15 |
| --- | --- | --- | --- | --- |
| LLF 64 minus LLF 128 | 0.124 | 6.27 | 10.57 | −1.369 |
| HLLC minmod minus LLF minmod | 0.445 | 7.14 | 9.25 | +0.247 |
| HLLC MC minus HLLC minmod | 0.462 | 9.10 | 13.53 | −0.295 |
| HLLC MC minus LLF minmod | 0.169 | 7.97 | 13.25 | −0.048 |

Here j denotes mode length. MC denotes monotonized central slopes. See [Toro, Spruce and Speares 1994](https://doi.org/10.1007/BF01414629) for the HLLC flux. The scalar projection on the right hand vector uses the real part of the complex inner product. For the last comparison the orthogonal component measures 7.96 per cent in the middle band. A single amplitude factor cannot remove the difference. The orthogonal part can include changes in the relative amplitudes of different modes as well as phase shifts. The comparison does not identify an accurate method or establish a convergence order.

The original pairwise ratios in replay/growth.csv use the right hand vector for normalization. The corresponding distances of 7.24 and 8.08 per cent use LLF at 64. Use common.csv for comparisons with the 6.27 per cent mesh sensitivity. The replay checks the two reduction orders and both real and complex transforms. Job 1761811 repeated all four earlier tables byte for byte before independently accumulating block averages in extended precision and calculating common.csv.

## Thermal checks

The planar streams start at ±1.5 km/s in a 2 comoving kpc/h box. A separate shear wave translates with the same speed. Both controls have zero acceleration. Both use the same fixed refined region, the same 240 steps and half the previous expansion increment cap to z = 44.69618. Internal energy and momentum are transferred across levels. The three methods use the auxiliary equation with beta = 1e-4. A fourth collision uses LLF minmod with beta = 1. The central half-width is 3/16 of the box. The [preceding calculation](../paired_shock_1761530) defines the entropy integral and the cell averages. Do not combine different clocks.

| Method | Shock S/S* at 32 | Shock S/S* at 64 | Shear heating at 32 | Shear heating at 64 |
| --- | --- | --- | --- | --- |
| LLF minmod | 1.232 | 1.149 | 58.75% | 12.06% |
| HLLC minmod | 1.131 | 1.110 | 37.74% | 7.84% |
| HLLC MC | 1.069 | 1.091 | 10.51% | 1.21% |
| LLF minmod with beta = 1 | 0.699 | 0.885 | | |

On the finer grid the cell average of the exact shock solution gives 1.045. The strong correction removes 5.49 per cent of initial total gas energy on the finer grid. For the weak correction all planar total energies agree with the initial values to roundoff. HLLC MC gives the smallest pressure error of the three methods on the finer grid, yet the entropy integral alone does not approach the continuum monotonically.

The three new live CDM controls use a 64 cubed base and initial cutoff 7. With LLF minmod, changing beta from 1 to 1e-4 leaves the density time series and the endpoint entropy records byte identical. The net correction at z = 47 removes 8.31, 8.01 and 2.16 per cent of initial internal energy for LLF minmod, HLLC minmod and HLLC MC. Similar integrated energies conceal different cancellations. All three end at z = 46.79934 with one leaf below the initial entropy minimum. The auxiliary treatment in the live CDM and plane checks differs from the conservative treatment of the gas pair. Production settings remain unchanged.

## Reproduction

On a CPU compute node run `bash rebuild.sh /absolute/path/to/a/fresh/directory` from the extracted archive. Use the reported environment in scores/versions.txt. No solver binary or snapshot is required. The portable archive uses archive.sha256. Original job manifests also reference cluster paths and raw diagnostics outside the archive. In replay, limit128 stores the original 128 averages restricted once to 64. The exporter checks direct restriction to 32 before discarding the larger arrays in the portable copy. The original 128 fields remain in [the mesh archive](../paired_window_1761126). The CDM replay uses the original density histories, stage budgets and recorded cell checks. The plane replay reads the disjoint leaf states. The growth replay uses the original gas density fields. Per-run logs and namelists document the choices.

| Grammar job | Evidence |
| --- | --- |
| 1761604 | Isolated extension of the density diagnostic to 64 cells per side. Solver 227cf7da and runner ed89b761. |
| 1761615 | Three live CDM controls with reader checks. Runner dadc5e20. |
| 1761627, 1761628 | Prepared 14 planar cases at 110b3b7b. The first array ended during validation. |
| 1761652 | Runner 72b3c53b reused completed runs, verified ordered sums and finished all 14 cases. |
| 1761693 | Unsupported thermal replacement on the composite path at 63cb8291. All six stopped before evolution. |
| 1761717 | Six conservative gas calculations with separate reader checks at 7c7c4124. Solver 8e0319ab and build 1760792. |
| 1761746, 1761755 | The exact mass sum exceeded the tolerance with a direct dot product. Compensated summation at b0d9b712 retained the tolerance and verified all wave and CDM measurements. |
| 1761747 | Direct gas comparisons at f9df40ac. |
| 1761811 | Independent replay at 99d1618e with common normalization. |

The original coarse plane histories reached 240 steps before a missing run-length argument selected the 120-step check. The finer plane histories stopped at the two-step check. The relative discrepancy of 2.58e-12 in the thermal sum is reproduced by the exact Fortran addition order. The replay checks the serial result against the logged value and bounds the difference from compensated summation. No simulation was repeated for either issue. The initial directory and the previous.err files retain the failures. No snapshots or backups were written.

The Astra review identified the need for a common normalization and a matched 128 cubed HLLC MC pair. The final pair is a separate experiment. No extrapolated result is used here.
