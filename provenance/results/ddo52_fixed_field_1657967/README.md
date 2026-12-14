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

## Sensitivity to azimuthal sampling

The frozen predictions also sample two sectors within 30° of the opposite major-axis directions. The table gives the QUMOND three-ring curvature minus the nominal halo curvature in dex. Every row compares the models in the same sector and uses the same H I map.

| H I weighting | Azimuth selection | QUMOND − NFW | QUMOND − DC14 |
| --- | --- | ---: | ---: |
| Natural | Full ring | −0.05391 | −0.07216 |
| Natural | Positive major axis | −0.12306 | −0.13107 |
| Natural | Negative major axis | +0.03215 | +0.00579 |
| Robust | Full ring | −0.04632 | −0.06456 |
| Robust | Positive major axis | −0.12850 | −0.13604 |
| Robust | Negative major axis | +0.04129 | +0.01333 |

The negative-axis sector reverses the full-ring ordering for both gas maps and both nominal halo profiles. The sector calculation samples the radial force of the fixed baryonic source. A tilted-ring analysis of observed velocities also requires projection, beam smearing, and noncircular gas motions. The primary prospective comparison remains the frozen full-ring statistic at 36″, 72″, and 108″. [Sector force predictions](primary_azimuthal_sensitivity.csv)

## Minimum sector mismatch with a centred spherical halo

We reanalysed the [archived sector medians](primary_azimuthal_sensitivity.csv)
in linear acceleration units. For each sector take the QUMOND median
minus the Newtonian baryon median. Call the two excesses e+ and e−.
The signs label the geometric axes in the map. A spherical halo adds a
common inward acceleration h at fixed radius. The smallest possible
maximum absolute error across the two sectors occurs at the midpoint
of the two excesses, clipped at zero. The triangle inequality gives
a lower bound of |e+ − e−|/2. Positive midpoints attain the bound here.

All entries except angle are in 10⁻¹² m s⁻². Differences use positive
minus negative sector. Each sector contains 11 of 64 azimuths.

| Map | Angle (arcsec) | Newtonian difference | QUMOND difference | Best h | Minimum maximum error |
| --- | ---: | ---: | ---: | ---: | ---: |
| Natural | 36 | 0.1131 | 0.7207 | 12.8845 | 0.3038 |
| Natural | 72 | −1.2619 | −6.0692 | 13.6958 | 2.4036 |
| Natural | 108 | 0.1382 | 0.8699 | 15.4874 | 0.3659 |
| Robust | 36 | −0.0377 | 0.1637 | 12.9318 | 0.1007 |
| Robust | 72 | −1.5522 | −7.3012 | 14.1459 | 2.8745 |
| Robust | 108 | 0.1652 | 0.8165 | 15.9903 | 0.3256 |

For each map the product of h and squared radius increases outwards.
A spherical profile with nonnegative shell masses can therefore attain
all three minima simultaneously. The mismatch arises from angular
structure even with unrestricted radial mass increments. The nominal
NFW and DC14 controls preserve the Newtonian difference to roundoff.

The comparison holds the baryons and centre fixed on one periodic mesh.
A halo with unequal radial forces on opposite sides can evade the bound.
The two maps share a galaxy. The result gives no detection significance
and uses no velocity residual. Sector medians differ from the proposed
paired means. The [grid analysis](../../tools/ddo52_vector_grid.py)
will record sector_bounds.csv for each mesh and angular sampling.
The [regression tests](../../tools/test_ddo52_vector_grid.py) check
the archived values, the halo controls, and reversal of the sector labels.
