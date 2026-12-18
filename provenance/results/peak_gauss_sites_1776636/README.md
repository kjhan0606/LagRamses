# Radial accelerations across the frozen parent positions

See ../peak_gauss_total_1776618 for the estimator. The input consists of
one LCDM snapshot near z = 49. Both prescriptions use the same gas.
The initial conditions defined the l and q selections from filtered total
LCDM matter and QUMOND gas peaks at or above two standard deviations.
The third set samples random cells. These Eulerian positions can overlap
in space. They are neither independent galaxies nor independent volumes.

The tsc arrays in metrics.npz have axes position, Gaussian width (1, 1.5,
2 L8 cells), and metric (scale, outer relative L2 error, signed QUMOND
minus scaled LCDM acceleration at four cells in m/s^2, inward flag).
The index arrays map direct particle audits to position rows. Grammar
1776636 reproduces job 1776618 at l_PP and compares direct integrals at
all 54 q sites and 128 locations each from l and random (seed 20261219).
groups.json reports per-width statistics. The parent summary.json and
total.tsv refer to the l_PP regression only. Grammar 1776646 uses the
same positions across all widths in stability/summary.json, requiring
inward acceleration at all radii for both models. Octants describe
spatial variation within a single periodic realization.

| Selection | Common / original | Median outer error (%) at sigma 1, 1.5, 2 | Positive at all widths | Negative at all widths |
|---|---:|---:|---:|---:|
| l | 13247 / 13610 | 2.62, 1.94, 1.51 | 6921 | 4255 |
| q | 14 / 54 | 5.85, 2.86, 0.91 | 6 | 5 |
| random | 3083 / 8192 | 5.17, 3.26, 2.21 | 1371 | 1039 |

At the l_PP pilot, the matched TSC error ranks at percentiles 78.8,
88.3 and 90.8 of the common l sample. A roughly five percent error
overstates the typical result there. The fraction of positive outermost
residuals stays close to 60 percent per width in l. The two CDM methods
disagree on the sign for at least one width at 9 of 126 paired inward l
positions. At those 126 positions the median direct errors are 2.63,
2.14 and 1.73 percent. Sign counts alone cannot identify a gravity law.
Selection strongly affects the inward fraction. The tiny common q set
and the spatial correlations preclude a population inference.
A physical comparison requires evolved galaxy profiles and a resolution
test at the radii of interest.
