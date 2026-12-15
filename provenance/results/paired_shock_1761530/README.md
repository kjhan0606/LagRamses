# Shock entropy in the expanding gas control for Paper II

The gas streams collide at the centre of a periodic box. An expansion fan forms at the periodic seam. The acceleration vanishes at every step. The calculation tests a numerical energy criterion before the comparison of gravity models. The result gives no rotation curve or cooling rate.

## Measurement

Use a box of unit width in supercomoving coordinates for an ideal monatomic gas. The upstream speed toward the plane is U. Denote the initial sound speed by c and elapsed supercomoving time by T. The shock speed in the incident gas frame is D = h + sqrt(h² + c²) with h = (γ + 1) U / 4. The front lies at distance (D − U)T from the plane. The density ratio R is D / (D − U). The pressure ratio P is 1 + γ U D / c². The integrated increase in log entropy proxy per unit initial gas mass is S* = 2 D T ln(P / R^γ). The rarefaction preserves entropy before wave interaction. See [Martel and Shapiro 1998](https://doi.org/10.1046/j.1365-8711.1998.01497.x) for the coordinate system and [the Euler Riemann problem](https://www.clawpack.org/riemann_book/html/Euler.html) for shock and expansion waves.

The code integrates density times ln(K/K_i) in a slab of half-width b in box units, with K = u/ρ^γ and u the internal energy density. The denominator is the initial mass of the whole box. All slabs in slabs.csv enclose both analytic shocks and exclude the analytic expansion fan. The full domain also includes spurious entropy from numerical mixing near the seam. The two measurements answer different questions. The total energy change cannot by itself locate the correction.

The first calculation integrates the exact conserved fields over the leaf cells, including both expansion waves. The second solves independently for the pressure ratio by bisection and uses geometric overlap with the shocked layer. The comparison recovers internal energy after averaging mass, momentum and total energy in each cell. Unresolved motion raises the entropy proxy around the front. The density plotted at each distance is the volume mean over two symmetric slices of base cell width. The integral accumulates individual leaf entropy contributions before binning.

## Main result

In the 2 comoving kpc/h box the upstream Mach number is 3.2274 in the shock frame. After 120 steps each shock has travelled only 2.528 base cells on the finer mesh. For b = 3/16 the continuum expectation is 1 in units of S*. The table compares the cell averages with the measurements. Mass and energy errors use the analytic slab integrals as denominators.

| Base mesh | β | Cell average | Measured | Mass error | Energy error |
| --- | --- | --- | --- | --- | --- |
| 16³ | 0 | 1.3210 | 1.4685 | −0.88% | −1.00% |
| 16³ | 1 | 1.3210 | 0.4380 | −0.96% | −25.41% |
| 32³ | 0 | 1.1353 | 1.2313 | −0.16% | −0.26% |
| 32³ | 1 | 1.1353 | 0.6918 | −0.24% | −12.38% |

On the 32³ mesh the ratios span 1.2241 to 1.2336 at β = 0 and 0.6907 to 0.6927 at β = 1 for b from 1/8 to 7/32 in steps of 1/32. The global change in total gas energy is consistent with roundoff at β = 0 and equals −10.96% at β = 1. Both meshes transfer internal energy and momentum between levels. The check identifies a loss of shock entropy at finite resolution. Two meshes cannot establish a converged limit.

The shear control translates a transverse wave without physical dissipation. At 32³ in the 2 kpc/h box the integrated internal energy increases by 57.85% for both settings. At 32³ in the 32 kpc/h box the increase falls from 3.1414% at β = 0 to 0.0122% at β = 1. All energies use supercomoving units. The larger box changes the cell width in the expansion term of the threshold. The shocks travel less than one base cell in the larger box. The shear result cannot calibrate the shock entropy or be subtracted from the shock result. The present evidence does not justify adopting β = 1 globally for production.

## Data and reproduction

Run `bash rebuild.sh /absolute/path/to/a/new/directory` on a CPU compute node from the extracted directory. The replay requires Python 3.13.11, NumPy 2.3.3 and Matplotlib 3.10.8 for the recorded environment. The script checks the archive and compares all three CSV files byte for byte. The figure files may depend on fonts. The standalone analysis requires no executable or snapshot.

The replay directory contains 16 compressed histories. The first array stores level, zero-based linear cell index, density, internal energy density and three momenta per volume. The last array stores the five fluid variables in the same leaf order. The clock array gives step, expansion factor, supercomoving time and proper time. The history array tracks both levels at five stages of the update. The end array contains the final integrals. The initial and final energy inventories agree with the cell sums. Both calculations check the central entropy integral against separate analytic solutions.

The run directory preserves the initial field generator, launch records, actual namelists, compressed logs, audits, 46 regression test results and hashes from the cluster. Original job hashes refer to the live directories and include intermediate binary diagnostics. The portable archive uses archive.sha256. The full simulation binaries and temporary diagnostic streams are excluded. No snapshot or backup was written.

| Grammar job | Operation | Revision |
| --- | --- | --- |
| 1758589 | Isolated diagnostic build | 227cf7dafb3ddf2ea4a24a4baa866f9d46c0b40d |
| 1761437 | GRAFIC inputs and schedule | 93c8a5c356df88acb6e446d2697c92175599c29d |
| 1761455 | Four tasks, 16 two-step checks and 16 independent 120-step runs | 70b88deaaac19d960ff4666ef662b33365c7202c |
| 1761495 | Two shocks, expansion fan and shear | 5515446ca2a8f43bf5be2b5c36c7d8a861a34bff |
| 1761530 | CSV replay, pressure solution, slab integrals and figure | efd5cfa63e01653e57c9e913573c91a3745cc8bc |

The executable SHA256 is `6b19bf325c865d3c444f41aeede4faa4623015a40279499fcf6c03e7eb7dc017`. The fixed central cube has side 1/4 with one extra level. The configuration uses a local Lax–Friedrichs flux, minmod slopes and synchronous steps. Only the expansion history uses the standard background. An analytic zero body force suppresses self-gravity. Cooling, stars, metals, feedback, dust and radiation are absent. The initial fields have uniform density and pressure. The streams start at ±1.5 km/s. The shear velocities are U times (1, cos(4πx), sin(4πx)). Both runs begin at z = 49 and finish at z = 44.69579.

The Astra review recommended separating the central shock from the expansion wave, comparing both continuum and cell averages, and keeping the strong replacement threshold diagnostic. The comparison follows all three recommendations.
