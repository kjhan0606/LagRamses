# Local changes in gas density from z = 94.52 to 85.87

Grammar 1775802 used four checkpoints of the two baryon-only runs.
See [the integrated mass comparison](../g434_growth_pair_1774920/)
for the common initial conditions and the fixed volume. The statistic
here is the time difference of the mean gas contrast inside R minus
that inside 2R, at each of 256³ fixed comoving cell centres. Each epoch
uses its own box mean. The radius encloses the stated baryon mass at
the cosmic mean. The radii span 2.33, 5.02 and 10.81 parent cells.

We integrate a piecewise constant field with 4 or 8 midpoint samples
per transverse direction and analytic vertical lengths. Direct sums
check the FFT results at 16 positions for each model and window.
Changing the quadrature changes each full-box RMS ratio by less than
0.05 per cent. This tests the integration, not the force resolution.

| Baryon mass (solar masses) | QUMOND RMS | Newtonian RMS | Ratio | Ratio excluding fundamental | Fundamental fraction of difference variance |
|---:|---:|---:|---:|---:|---:|
| 1e9 | 1.148e-6 | 5.507e-8 | 20.85 | 21.73 | 0.00431 |
| 1e10 | 2.445e-6 | 7.737e-8 | 31.60 | 130.80 | 0.0208 |
| 1e11 | 5.355e-6 | 3.467e-7 | 15.45 | 168.30 | 0.0947 |

The last column is a box statistic repeated on every row for a
given radius and quadrature. The six fundamental waves contribute
little to the squared difference but removing them strongly reduces
the Newtonian denominator at the two larger radii. RMS includes both
signs. It does not measure the growth rate of bound objects. The
apertures overlap, and those with centres in the initial refinement
mask can cross its boundary.
