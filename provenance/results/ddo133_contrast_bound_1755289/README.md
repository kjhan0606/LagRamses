# Least peak density contrast for a finite DDO 133 m=2 match

Grammar 1755289, f614b2b. In each [deprojection](../ddo133_remap_1754481/README.md) the prescribed mean halo density, core and truncated tail follow the [finite model](../ddo133_finite_halo_1754955/README.md). We independently vary complex density quadrupoles in the core, in each of n consecutive groups of 1 arcsec shells and in the tail. The common cap limits their peak fractional departures from the angular mean. The target b stacks both planar m=2 force components of QUMOND minus Newtonian baryons at 147 radii. Divide b and the response M by the original norm of b.

For a residual tolerance t and unit complex vector w, any feasible peak contrast is at least

    (Re(w† b) − t) / sum(abs(M† w)).

A feasible profile gives the upper bound. [Certificates](products/certificates.npz) store full responses, normalized targets, dual vectors and feasible profiles expanded onto the fine shells. Group columns before evaluating the dual expression. The widths of all feasible brackets are below 0.0005. The disallowed cases have Re(w† b) − sum(abs(M† w)) > t even at unit cap.

| Annular zones | 10% error | 5% error | 1% error |
|---|---:|---:|---:|
| 4 | infeasible | infeasible | infeasible |
| 8 | 0.540–0.554 | 0.617–0.640 | infeasible |
| 16 | 0.532–0.547 | 0.588–0.616 | 0.700–0.740 |
| 146 | 0.530–0.546 | 0.586–0.614 | 0.687–0.726 |

Ranges enclose the nine geometry-specific minima. Four fixed zones leave 10.55–15.12% even with unconstrained coefficients. Other partitions can change this result. The 146-zone width (17 pc) is smaller than the 62.5 pc field grid. The 1% target measures approximation of the sampled field and has no associated solver accuracy guarantee. The radial monopole is matched by construction. No distribution function, prevalence, velocity detection or cosmological exclusion follows.

[Summary](products/summary.csv) · [Bounds](products/bounds.csv)
