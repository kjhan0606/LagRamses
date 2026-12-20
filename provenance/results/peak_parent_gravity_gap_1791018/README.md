# Newtonian control for the full initial spectrum

Grammar job 1791018 used QUMOND 1781089, Newtonian gas 1790987
and ΛCDM 1781202 at a = 0.02000715729523397.
The Newtonian manifest at
`/gpfs/kjhan/RAR_QUMOND/runs/peak_reference_newton_1790987/artifacts.sha256`
has SHA-256 `f97953423f5bf21ac6f2d207f0d0e589dce6d51c35fc1a92f5c88c6f76b48113`.
The earlier test 1791000 substituted Q for N to check the analysis.
Only 1791018 uses the independent Newtonian run in this pair of tests.

[The Fourier measurements](bands.csv) compare the gas fields at the
final epoch. [The site measurements](sites.csv) give the gas density
contrast inside two cells minus the contrast in the surrounding shell
out to four cells. Selected values are dimensionless.

| Site | QUMOND | Newtonian gas | ΛCDM |
|---|---:|---:|---:|
| l_PP | 6.99072 × 10⁻⁶ | 1.43331 × 10⁻⁶ | 0.0892674 |
| q_PP | 4.28391 × 10⁻⁵ | 5.65355 × 10⁻⁶ | 0.0697246 |

[Job 1794877](../peak_short_law_1794877/) reproduced the six sites
and ten bands from snapshots. See the [experiment record](../../short_wave_parent_2026-12-20.md)
for the metric, initial accelerations and limits of the comparison.
