# DDO 133 enclosed mass direction and minimum change by shell

Grammar 1755793 ran 6a6faee. We fixed the exterior NFW mass at
0.15 R200c, beyond the [largest required join](../ddo133_joinmin_1755784/README.md)
on this grid. The comparison uses a photometric mass assignment and
ten QUMOND predictions. The speed tolerances are the [published errors](../ddo133_shellpower_1755737/products/errors.csv)
times a common multiplier. No observed galaxy speed was read.

## Direction

We tested whether the enclosed dark mass can stay at or below NFW
on all ten rings (deficit), or at or above NFW (excess). For each
test we clipped the permitted enclosed mass intervals to that side
and applied the shifted concave envelope. Crossing means every
admissible solution has both signs among the rings. An unchanged
profile satisfies all intervals with the original NFW mass.
These labels describe existence at sampled radii. They do not
follow particles or determine how the density changes between rings.

## Minimum amount

The eleven bins end at the ten ring radii and the exterior join.
A linear program minimizes half the sum of absolute differences
between the candidate and original NFW shell masses. Fixed total
mass makes this equal to the sum of the positive changes. The
constraints enforce the speed intervals, nonnegative and declining
shell densities, and a final density at least equal to the local
NFW value at the join. Enclosed mass is continuous there. Density
may jump downwards. We verified the constraints, the objective,
agreement on unchanged cases with the previous join calculation
and monotonicity as the tolerances shrink.

The minimum provides a lower bound on redistribution at finer
resolution. The minimizing profile need not be unique and is free
to cross NFW even where a one-sided solution exists. The objective
does not specify the energy or mechanism for changing the profile.

## Results

| Error scale | Unchanged | Deficit | Excess | Crossing | Median minimum (solar masses) | Median fraction inside join |
|---|---:|---:|---:|---:|---:|---:|
| 1 | 2 | 252 | 142 | 36 | 1.156 × 10⁸ | 2.18% |
| 0.5 | 0 | 177 | 107 | 148 | 1.728 × 10⁸ | 3.18% |
| 0.25 | 0 | 150 | 77 | 205 | 2.081 × 10⁸ | 3.91% |

At the published error scale the +0.11 dex concentration setting
admits a deficit in all 144 assignments. At −0.11 dex, 139 admit
an excess and five require a crossing. At zero offset 108 admit
a deficit, three admit an excess, two need no change and 31 require
a crossing. This dependence on the assumed reference profile makes
concentration an essential variable for matched zoom comparisons.
The counts describe a discrete sensitivity grid for one galaxy.

[Budgets](products/budget.csv) · [Mass profiles](products/profiles.csv) · [Counts](products_summary.txt)
