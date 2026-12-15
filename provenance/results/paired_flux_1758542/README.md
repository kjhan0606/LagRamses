# Riemann solver dependence of the early ΛCDM gas

Changing LLF to HLLC reduces the rise in internal energy for each
matched control. The contrast growth vectors remain sensitive to
the grid. Retain both solvers for diagnosis and keep defaults unchanged.

## Matched runs

Grammar array 1758520 at 59745134 ran four adiabatic gas plus live
CDM controls. The 16³/32³ cases used binary 1758169 and the 32³/64³
cases used binary 1758414. The [paired analysis](../../tools/paired_flux_audit.py)
at 6e88e213 reproduced all four earlier [LLF records](../paired_mesh_1758466/README.md)
including the inventories, entropy summaries and growth table.
It checked the same input files, identical initial forces, identical
step clocks, and a single change to the Riemann solver in each namelist.
All four trajectories reached z = 48. No snapshots or backups were written.
Job 1758542 passed [33 tests](analysis/tests.log) and all matched checks.

## Measurements at z = 48

U is the volume integral of internal energy density in code units,
divided here by its initial value. Growth refers to the RMS gas
contrast on the common 16³ analysis mesh in the band 0 < |j| ≤ 7.
The final column gives the distance between the two complex growth
vectors divided by the HLLC growth-vector norm.

| Base grid | Reconstruction | U/U₀ LLF | U/U₀ HLLC | Growth LLF | Growth HLLC | Vector shift |
|---|---|---:|---:|---:|---:|---:|
| 16³ | Minmod | 1.5584 | 1.4720 | 2.0947% | 2.1200% | 24.55% |
| 32³ | Minmod | 1.1647 | 1.1540 | 2.3258% | 2.3325% | 7.10% |
| 16³ | Constant | 2.2416 | 1.8791 | 1.8091% | 1.8559% | 42.40% |
| 32³ | Constant | 1.6838 | 1.5411 | 2.1652% | 2.1889% | 23.41% |

The minmod runs use the 0.00075 expansion limit for 28 steps and
the constant runs use 0.000375 for 60. Interpret changes within a row.
At the last step on the finer grid, U exceeds the resolved smooth
compression ceiling using the full density distribution by 3.33%
with minmod LLF and 2.35% with minmod HLLC. The corresponding rises
in the mass-weighted mean ln K are 0.1452 and 0.1359. The largest
relative global flux imbalance in total energy is below 2.3 × 10⁻¹⁴.

With minmod, doubling spatial sampling moves the growth vector by
17.26% of its finer norm for LLF and 23.46% for HLLC. For 5 < |j| ≤ 7
these changes are 34.92% and 43.45%. Lower heating alone does not
establish a better spatial solution. The present tests also stop
before the earlier [29th-step failure](../lcdm_thermal_1757995/README.md).
They provide no evidence that HLLC would stay positive over longer
intervals. A smooth periodic shear advected across the same hierarchy
would give an independent reference for spurious heating, with no
physical compression or shocks in the analytic flow.

[Scalar measures](analysis/growth.csv) · [Vector measures](analysis/vectors.csv) ·
[Audit](analysis/audit.json) · [Checksums](archive.sha256)

Original records are in `/gpfs/kjhan/RAR_QUMOND/runs/paired_flux_from_1758466`
and `/gpfs/kjhan/RAR_QUMOND/analysis/flux_audit_1758542`.
Raw manifests refer to the uncompressed files.
