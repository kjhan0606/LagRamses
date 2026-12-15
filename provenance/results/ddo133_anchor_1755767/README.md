# How far inward must the assigned NFW exterior apply in DDO 133?

Grammar 1755767 used e2c953a. We paired 48 fine-grid baryon maps
with the nine [photometric halo choices](../ddo133_parent_screen_1755010/README.md)
for their stellar light and M/L. The same assignment applies across
the two centres, position angles and H I reductions. The join radius
a is a fraction of the parent-convention R200c. The project stellar
mass relation, concentration and dark fraction retain their original
calibration. We checked that the assigned NFW mass at the converted
R200c divided by that dark fraction recovers each parent mass.

For r ≥ a the enclosed dark mass is fixed to the assigned NFW curve.
Inside a we permit arbitrary nonnegative, nonincreasing spherical
density. Enclosed mass is continuous and the density may step down
at a. With m = GM and x = r³, let s be the exterior derivative dm/dx
at a. Then m−sx must be nondecreasing and concave up to the fixed
endpoint m(a)−sa³. We apply the [shell feasibility test](../ddo133_shellbound_1754588/README.md)
to these shifted mass bounds, bisecting on the largest absolute
speed error over ten rings. For nominal offsets at 0.055, 0.1 and
1 R200c we also tested linear feasibility just above the optimum
and below it when positive by more than 0.0001 km/s. For each
assignment the speed floor must lie between the unrestricted and
pure NFW errors and cannot rise as the join moves outwards.

## Results

The table combines 216 assignments at each centre. A free match
attains the unrestricted speed floor within 0.000001 km/s.
The last column counts explicit solutions inside all ten marginal
error bars. A solution outside one bar need not exclude a different
solution within all bars.

| Join / R200c | Largest floor Iorio (km/s) | Largest floor P3 (km/s) | Free matches / 432 | Within errors / 432 |
|---|---:|---:|---:|---:|
| 0.055 | 9.394 | 8.900 | 163 | 230 |
| 0.075 | 6.776 | 6.269 | 312 | 375 |
| 0.100 | 1.477 | 0.947 | 426 | 432 |
| 0.150 | 0.0046 | 0.415 | 432 | 432 |

At 0.1 R200c the six raised floors all use truncated light, M/L 0.3,
stellar offset +0.15 dex and concentration offset −0.11 dex. Even
these admit small residuals. Under independent Gaussian errors, the
[smallest marginal error](../ddo133_shellpower_1755737/products/errors.csv)
is 2.4 km/s, so at 0.1 R200c the full distance of each exhibited pair
is at most sqrt(10) × 1.477 / 2.4 < 1.95. This is below the 2.563
needed for 90% optimal recovery with equal priors. This bound does
not assume that the ten residuals share a sign. Correlated errors
require a separate calculation.

These are sensitivity settings on one galaxy. No rotation speeds were
read. Shifted centres borrow the same uncertainty scale. The join is
an imposed exterior constraint and gives no evidence for the frequency
or stability of these interiors in cosmological runs. The analysis
motivates measuring the inner profiles in independently selected zooms.

[Assignments](products/limits.csv) · [Summary by centre](products_summary.txt)
