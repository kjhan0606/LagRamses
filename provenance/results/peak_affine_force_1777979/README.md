# Removing the mean acceleration gradient of the early L14 peak

At each separation we average the vector difference in acceleration
separately for paths along x, y and z. The three columns form a matrix
of mean increments. Dividing it by the separation gives the best
constant gradient in least squares. Subtracting these means removes
the contribution of any affine acceleration field to the increments.
The operation leaves variations in the gradient, including any larger
scale curvature. It cannot identify which masses generated the field.

Grammar 1777979 reproduced the path counts and uncentred rms values
of [1777761](../peak_triple_increment_1777761/) on all nine selections.
See [analytic tests](../peak_affine_force_1777978/) and the independent
[compression and shear comparison](../peak_aperture_tensor_1778005/).
Here Q and N share baryon-only initial conditions and differ in gravity.
L is the LCDM run. After excluding five layers the sample contains
28,062,762 cells. Fractions below divide rms amplitudes, not powers.

| Proper separation (pc) | Q residual / Q | N residual / N | L residual / L | Residual Q/N | Residual Q/L | Residual Q,N cosine |
|---|---:|---:|---:|---:|---:|---:|
| 91.13 | 5.561% | 5.545% | 95.96% | 8.133 | 0.000429 | 0.9400 |
| 364.52 | 5.518% | 5.503% | 94.28% | 8.131 | 0.000511 | 0.9400 |
| 1458.09 | 5.348% | 5.338% | 90.15% | 8.124 | 0.000661 | 0.9397 |

The mean gradient dominates both baryon-only fields. Its trace ratio
Q/N is 8.719–8.720. The enhancement also persists for the much weaker
departures from a constant gradient, although their alignment falls
from about 0.994 to 0.940. The mean gradient accounts for much less of
the LCDM increments. The Q/L ratios consequently fall when we remove it.

The shortest separation is sensitive to the interface cut. Including
all paths raises the residual fraction in Q from 5.56% to 7.08%.
Removing only two layers gives 5.64%. At 1458 pc the three values
are 5.35%, 5.49% and 5.42%, respectively. The small residual requires
a resolution check. CDM particle discreteness may also contribute
to the LCDM variation, especially on the cell scale. Neither the
initial transfer differences nor these effects can be assigned to
the gravity law by the three-way comparison.
