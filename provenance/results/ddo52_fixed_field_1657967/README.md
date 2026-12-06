# Compiled lagRamses force validation for DDO 52

Grammar job 1657967 completed in 4 min 2 s with exit code 0:0. The four HDF5 snapshots are retained in `/gpfs/kjhan/RAR_QUMOND/runs/ddo52_fixed_field_1657967`. Each is 3,585,642,400 bytes, for a total of 14,342,569,600 bytes (13.36 GiB). [Slurm accounting](slurm_accounting.txt) · [Output policy](output_policy.txt) · [Namelist paths](effective_namelist_paths.txt)

The Newtonian and QUMOND calculations use identical baryons within each H I reduction. All four solves use a uniform 256³ mesh in a periodic 64 kpc box. The force error is the L2 norm of the difference between the compiled and discrete reference force vectors divided by the L2 norm of the reference force vectors over all cells. The ring error is the largest fractional difference in ring-median inward acceleration at 36″, 72″, and 108″.

| H I weighting | Gravity | Whole-grid relative L2 force error | Maximum relative error at the three rings |
| --- | --- | ---: | ---: |
| Natural | Newtonian | 3.683 × 10⁻¹³ | 2.506 × 10⁻¹⁴ |
| Robust | Newtonian | 3.681 × 10⁻¹³ | 2.881 × 10⁻¹⁴ |
| Natural | QUMOND | 1.582 × 10⁻¹² | 3.431 × 10⁻¹⁴ |
| Robust | QUMOND | 1.581 × 10⁻¹² | 3.269 × 10⁻¹⁴ |

The checks of the Poisson operator recovered the Newtonian baryonic source with relative L2 errors up to 1.515 × 10⁻¹³ and the QUMOND phantom source with relative L2 errors up to 7.145 × 10⁻¹³. The compiled and reference three-ring curvatures differ by at most 7.11 × 10⁻¹⁵ dex among the four field solves. The independent ring comparison uses the matching grid of [reference job 1630196](../ddo52_force_grid_1630196/README.md). The agreement measures the fixed-source discretization on the shared uniform grid. AMR, periodic-volume sensitivity, and the comparison with observed speeds require separate measurements. The prospective predictions were frozen before any observation was opened. [Whole-grid checks](field_checks.json) · [Ring comparison and input checksums](reference_comparison.json) · [Frozen predictions](frozen_prediction.json)
