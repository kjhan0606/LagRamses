# How closely can one spherical halo follow two NGC 2403 field calculations?

At each stellar normalization we fit the QUMOND predictions with the corresponding Newtonian disc and one spherical halo. Both fields use the same prescribed baryonic maps. The [force calculations](../ngc2403_table2_1751183/) used a 256 kpc periodic box and cell widths of 125 and 62.5 pc. Only the ring radii and speed errors set the sampling and weights. The fit does not use the measured speeds. The two grids are numerical approximations on the same rings. They supply no additional observations.

Let k bound the largest absolute speed residual in units of the SPARC speed error. The halo density is nonnegative and nonincreasing. The first two columns allow independent constant densities in successive shells, subject to ordering. The other columns add convexity in squared radius. We refit the halo in every column. Only the last column requires one set of halo parameters for both resolutions.

| Stellar M/L | Ordered 125 pc | Ordered 62.5 pc | Convex 125 pc | Convex 62.5 pc | Convex on both |
| --- | --- | --- | --- | --- | --- |
| 0.50 | 0.004377 | 0.008450 | 0.09945 | 0.10557 | 0.11503 |
| 0.70 | 0.000947 | 0.002575 | 0.06371 | 0.06903 | 0.09857 |

[Separate fits](bounds.json) include every density weight and a four-edge test. The [common fits](common.json) give rationally checked intervals of [0.1150269, 0.1150276] and [0.0985651, 0.0985658]. At 5.47 kpc the two grids alone require k of at least 0.08438 and 0.08662, respectively, even if the dark squared speed can vary independently at each radius. The two intervals must overlap at a common dark squared speed. The grid comparison does not establish convergence. These results describe a degeneracy between deterministic predictions. They give no confidence level, membership probability for the halo population, equilibrium test or independent validation of QUMOND.

## Tests of the density restriction

For any four ordered edges, take volume averages of density and squared radius in the three adjacent shells. Convexity requires the middle density to lie at or below the chord joining the outer two in the plane of the averages. The inequality follows by integrating the three-point convexity inequality after multiplying by the full span in squared radius. The largest lower limit among all quadruples need not be sufficient. At M/L 0.70 and 125 pc the largest lower limit is 0.06073 and a full fit requires about 0.06371. At M/L 0.50 the strongest four edges are 7.95, 8.94, 10.93 and 11.92 kpc on both grids. The edges were chosen retrospectively.

Write the density as a nonnegative mixture of max(1 − r²/a², 0), allowing a constant term in the infinite scale limit. In the variable x = r², integration of the positive second derivative measure twice gives this representation for nonnegative decreasing convex densities with finite enclosed mass at the measured radii. The squared speed kernel K(r,a) for unit 4πGρ(0)/3 equals r² − 3r⁴/(5a²) inside a and 2a³/(5r) outside a.

Positive weights and explicit scales verify each upper bound. To verify a lower bound, the archived vector w must satisfy w·K(a) ≥ 0 for every a and w·(v² − b) < 0 throughout the allowed speed intervals. Here b contains the squared baryonic speeds. On each interval between radii the first sum has the form A + B/a² + C a³. Its only possible interior minimum for a nonconstant sum has B and C positive and a⁵ = 2B/(3C). Test the endpoints, the interior minimum and the limit at infinity. The second sum takes its maximum at the upper speed bound for positive weights and the lower bound for negative weights. The [rational audit](provenance/tools/rar_convex_pair.py) checks both inequalities and the constructive fits directly on the archived decimal values. The audit does not bound uncertainties in the force solver.

## Replay

Grammar 1760379 at 08d8e96c calculated the separate fits. Grammar 1760388 at b5f487a9 reproduced bounds.json byte for byte, added the common halo fits and checked all six bounds. Grammar 1760406 evaluated the analytic Kuzmin density by quadrature and reconstructed the four numerical speed residual series independently. All jobs used one CPU and produced no simulation dumps. The [accounting](accounting.txt) includes elapsed times and peak memory.

Run sha256sum -c inputs.sha256 artifacts.sha256 in the present directory and then the same check in figure/. To reproduce on a compute node, copy the provenance directory into an empty working directory. Run python -Bs provenance/tools/rar_convex_pair.py followed by python -Bs /path/to/figure/rar_halo_fig.py. Use NumPy, SciPy and Matplotlib with assertions enabled. The [Kuzmin integral](figure/kuzmin.csv) uses G = M = b = a0 = 1. The [numerical residuals](figure/paired_speeds.csv) are in units of each ring's error. The [figure](figure/halo_degeneracy.pdf) uses the fits from both grids. All galaxies and radii used here belong to the development analysis.
