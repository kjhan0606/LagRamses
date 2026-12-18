# Local acceleration in two LCDM zoom resolutions

Grammar 1778547 used the [same 343 sites](../peak_cut13_mass_1778545/)
at a = 0.01007596192292711. We subtract the weighted mean acceleration
within 1458 pc from the mean within each smaller radius. The normalized
weight is proportional to (1−r²/R²)³ inside R. The difference cancels
constant and linear fields.

For a CDM particle at distance d, the shell theorem multiplies its
point acceleration by the difference of enclosed window fractions.
The fraction is (315/16) times the integral of t²(1−t²)³ from zero
to min(d/R,1). Contributions vanish outside the larger sphere.
We checked the polynomial against quadrature. We also applied the
same kernel to CDM masses after cloud-in-cell assignment (CIC) at
each native spacing. The AMR estimate uses the total saved acceleration,
including gas, averaged to common L13 cells before applying both weights.
The columns give the L2 norm of the L13 minus L14 vector divided by
the corresponding L14 norm over all sites. The CSV uses m/s².

| Inner radius (pc) | CDM particles | CIC masses | AMR field |
|---:|---:|---:|---:|
| 365 | 3.10% | 14.72% | 13.67% |
| 729 | 1.44% | 12.19% | 11.43% |

At 729 pc the cosine between the CIC and AMR resolution differences
is 0.974, compared with 0.114 between the direct and AMR differences.
The CIC minus AMR difference of the changes has 23.37% of the AMR
change norm. The mass assignment and sampling on each mesh reproduce
much of the resolution dependence. This comparison does not isolate
the force solver error. Direct summation still uses particles evolved
on their respective grids.

This is a compensated spatial average, distinct from the
[unfiltered increments](../peak_cut13_plot_1778241/). Check the force
used in the evolution at the target radii even when direct estimates
agree. The early peak does not establish convergence in a rotating disc.
