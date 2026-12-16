# Independently normalized initial L12 gas retention in the Group 434 zoom

We integrated the original z = 99 GRAFIC baryon density over the
54,186,424 marked level-12 cells. All coordinates matched the native
step-eight HDF5 finest leaves, with no duplicates or unmatched mask
cells. The checkpoint chain recorded no regrids, star births or
sink births before this comparison. All input levels have the same
scale factor, so the startup GRAFIC growth rescaling is unity. The
gas mass in the initial finest cells is 7.882157800994e-4 in box
code units.

The exact total is lower than the lower limit obtained from the
conserved level tag by 4.22e-11 of the initial mass at step 8 and
1.33e-9 at step 24. The strict coupled bounds are therefore infeasible.
Job 1766180 measures the discrepancy. Job 1766188 allows exactly
the minimum correction required to make the total feasible and
puts that correction into either spatial category when reporting
the extremes.

| Redshift | Initially L12 gas presently at L12 or finer, conditional on minimum relaxation | Originally L12 gas presently outside fixed mask, same condition |
|---:|---:|---:|
| 97.50 | 99.9990% | 0.000016% |
| 94.52 | 99.9946% | 0.000087% |

The conditional estimates quantify early tracer-based retention.
The minimum correction is a measured consistency deficit, not an
upper bound on mixing or advection error. These are not fitted
halo membership fractions, and the high fraction does not establish
later galaxy or fragmentation resolution.

Both diagnostics use only existing snapshots. Grammar job 1766189
replaces the strict-only job 1766177 and will use the same
normalization after the z-near-86 tag analysis.
