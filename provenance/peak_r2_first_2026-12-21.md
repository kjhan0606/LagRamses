# First gas step across the wider region at z = 99

Both lagRamses readers accepted the [wider initial conditions](peak_r2_zoom_2026-12-21.md).
The runs started from common phases and reached a = 0.01000222816632185
after one coarse step. They use different gas transfers and backgrounds.
QUMOND here uses baryons with a phenomenological Λ background.

## Execution and registration

Grammar ran revision f360919b on shared resources. The archived
[QUMOND input](results/peak_r2_first_q_1799630/effective.nml)
and [ΛCDM input](results/peak_r2_first_l_1799631/effective.nml)
came from the files below.

- `/gpfs/kjhan/RAR_QUMOND/runs/peak_r2_first_q_rAVryROG/effective.nml`
- `/gpfs/kjhan/RAR_QUMOND/runs/peak_r2_first_l_z563P2xL/effective.nml`

Each job reserved up to 8 GiB for diagnostics. Free space at the
start exceeded 87 TB. A dump would have cost about 5 to 8 GiB.
The single dummy output at a = 1.1 and t = 10¹⁰⁰ was unreachable.
Both periodic intervals were 10⁹ steps. No snapshots or backups formed.

| Quantity | [QUMOND](results/peak_r2_first_q_1799630/summary.json) | [ΛCDM](results/peak_r2_first_l_1799631/summary.json) |
|---|---:|---:|
| Grammar job | 1799630 | 1799631 |
| MPI tasks | 16 | 8 |
| Elapsed seconds in Slurm | 114 | 152 |
| Initial grids on L11 | 755,621 | 827,362 |
| Box gas mass in code units | 1.000000024261 | 0.156513330721 |
| Relative error in gas mass inside the refinement mask | +2.43 × 10⁻⁸ | −1.67 × 10⁻⁸ |
| Minimum logged internal energy in code units | 1.657 × 10⁻¹² | 1.734 × 10⁻¹³ |

The [QUMOND check](results/peak_r2_first_q_1799630/checked.json)
found a positive minimum. The largest relative residual in the
field solves was 4.29 × 10⁻¹⁰ or less. This residual does not measure
the error in the force across AMR boundaries. The [ΛCDM reader](results/peak_r2_first_l_1799631/checked.json)
reproduced the particle forecast on each level, with 23,834,931 CDM
particles in the full box and 6,618,896 on L11 after buffering.
The refinement mask covers 6,044,968 fine cells before buffering.
The common origin selection covers only 3,662,336. These counts
do not establish the number of particles in a galaxy.

## Clocks and heating

[Grammar 1799656](results/peak_r2_heat_1799656/summary.json)
read the compact L14 and wide L11 logs at revision 1b728f1f.
The [analysis](tools/peak_r2_heat.py) integrated each background
over the reported code step. It used a 100 h⁻¹ Mpc box and the
velocity unit 10⁹/a cm s⁻¹ to convert the change in gas energy.
The following values apply to the entire wide box during the cooling
operator alone. Both steps gave net heating.

| Quantity | QUMOND | ΛCDM |
|---|---:|---:|
| Integrated proper time (s) | 4.57346 × 10¹¹ | 1.80936 × 10¹¹ |
| Initial T/μ (K) | 133.179 | 132.699 |
| Mass-weighted change in T/μ (K) | ≈0.01058 | 0.01062 |
| Specific energy gain (erg g⁻¹) | ≈1.32 × 10⁶ | 1.325 × 10⁶ |
| Mean rate (erg g⁻¹ s⁻¹) | ≈2.89 × 10⁻⁶ | 7.32 × 10⁻⁶ |

The ratio of integrated durations is 2.528. The ΛCDM clock agrees
with the integration to 0.8 parts per million. For each run the
integrated endpoint differs from the printed expansion factor by
7.6 × 10⁻⁹, about 0.34 per cent of the short change in a. The
comparison of expansion factors therefore has limited precision
when expressed as a fraction of the step.

[The original check](peak_r2_heat_plan_2026-12-21.md) stopped in
job 1799652. Subtracting two global energy sums underestimated the
sum of local ΛCDM increments by 0.0192 per cent for the compact
control and 0.1965 per cent for the wide run. Both miss the specified
0.01 per cent tolerance. The wide energy increment is only about
10⁻⁷ of the total. Subtraction amplifies the effect of summation
errors. The logs alone cannot prove the cause of the discrepancy.

The ΛCDM column uses the changes that the solver applied locally.
Each level agrees with its source term within 10⁻⁷ in relative
terms. The summed discrepancy relative to the source is −1.25 × 10⁻¹²
in the wide case. QUMOND logged only global energy changes and no
separate clock. Its estimate lacks these cross-checks. Future paired
runs should enable RAR_COOLING_LEVEL_SUMMARY=1 on both branches.

## Scope

The inputs enable cooling, heating, metal enrichment, stellar and
AGN feedback, with dust and ray tracing disabled. The L11 setting
for stellar birth applies only to this startup test. These results
do not test star formation, black hole growth, feedback, temperature
extrema, or later contamination by coarse particles. The small
difference in heating cannot be attributed to the gravity law.
Use the parent gas histories to identify the material that feeds
the peak before choosing the finer region for a rotation curve.
