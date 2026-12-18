# Smoothed radial acceleration at l_PP

Grammar 1776618 reads a single LCDM snapshot near z = 49. The QUMOND solve
uses its gas alone on the periodic 256 cubed grid. We smooth the gas and
the effective density from the nonlinear flux divergence after solving.
The LCDM reference adds the CDM contribution integrated directly from
Gaussian particles to the same Newtonian gas term. All accelerations in
total.tsv are signed inward in m/s^2. The two leading columns give Gaussian
sigma and radius in L8 cells.

At each width, fit one nonnegative scale multiplying the LCDM profile
at radii up to two cells. Measure the relative L2 prediction error against
QUMOND from above two through four cells. Each radius has the same weight
as its lattice multiplicity in the earlier shell comparison. These radii
are correlated. This is a shape diagnostic at one peak, with no statistical
significance assigned.

| Sigma | Inner scale (direct) | Outer error (%) direct | Matched TSC | Raw CIC | Raw TSC |
|---|---:|---:|---:|---:|---:|
| 1 | 0.73472 | 4.990 | 4.996 | 8.105 | 2.780 |
| 1.5 | 0.75644 | 5.280 | 5.248 | 7.577 | 3.981 |
| 2 | 0.79175 | 5.423 | 5.375 | 7.128 | 4.644 |

Matched TSC reproduces the direct outer error to within 0.05 percentage
points across the three widths. At four cells the QUMOND acceleration
exceeds the rescaled direct prediction in all three cases. The inner
scale is below unity, so this sign need not hold before rescaling.
The unsmoothed Newtonian gas and QUMOND profiles reproduce the archived
parent shell averages at all 14 radii. Gas resolution and the discrete
QUMOND source remain common to both comparisons.

The smoothing changes the observable. The exercise cannot establish a
late-time disc RAR, validate AMR forces, or constrain a galaxy population.
