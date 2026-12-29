# Can gas rotation resolve an imposed change in the QUMOND field?

In three of the five galaxies that pass a basic rotation test at
all 14 radii, gas motion changes the radial RAR residual more than
the imposed external field does. This comparison of scales motivates
a test of how well gas rotation traces gravity. It does not establish
a correlation with environment.

[Figure](response.pdf) · [Field responses](response.csv) ·
[Rotation checks](support.csv) · [Individual rings](kinematics.csv) ·
[Original design](../../iv_field_design.md)

## Reading the figure

D measures the outer minus inner mean of log₁₀[g/F(g_bar)] in dex.
F is the empirical radial acceleration relation. The outer window has
lower geometric mean baryonic acceleration in all eight galaxies.
Both windows can be in the low acceleration regime.

The left panel shows how D changes in QUMOND when the imposed
Newtonian acceleration increases from 0.003 to 0.03 a₀ at fixed
baryon distribution. Points give the average over six directions.
Lines span their range. Circles use the azimuthal median of the inward
force and squares use its mean. For the median force the change is
negative in seven galaxies when averaged over directions and in six
for every direction. In m11h the average changes sign with the force
statistic, from +0.00073 dex for the median to −0.01134 for the mean.

The right panel compares D inferred from the mean azimuthal speed
squared divided by radius with D from the Newtonian field reconstructed
from FIRE-2 gas, stars and dark matter within 20 kpc. The horizontal
scales differ. The gas velocities come from FIRE-2. They have not
evolved in the imposed QUMOND field. The uniform acceleration cancels
in relative Newtonian forces for fixed sources.

## Rotation checks

The original cut requires positive mean rotation and at least 100
effective neutral gas samples in every ring. Seven hosts pass.
All eight outer rings of m11i lack enough samples. After the first
comparison we also tested whether mean rotation exceeds both the
root mean square radial speed and the azimuthal velocity dispersion.
The table gives the original median-force results and the subsequent
count of rings that pass both tests.

| Host | Field change (dex) | Gas minus gravity (dex) | Passing rings |
| --- | ---: | ---: | ---: |
| m11b | −0.0482 | −0.0289 | 14 |
| m11c | −0.0621 | −0.2600 | 14 |
| m11d | −0.0136 | −0.1112 | 14 |
| m11e | −0.0797 | −0.0111 | 0 |
| m11h | +0.0007 | −0.1133 | 14 |
| m11i | −0.0923 | unavailable | 6 |
| m11q | −0.0901 | −0.5900 | 6 |
| m11v | −0.0215 | −0.0036 | 14 |

Radial motion dominates in every outer ring of m11q and every ring
of m11e. The large shifts in m11c, m11d and m11h survive the cut.
At 13.75 kpc in m11c, mean rotation is 43.58 km/s and the root mean
square radial speed is 43.53 km/s. A marginal pass does not establish
centrifugal equilibrium. The neutral fraction is a weighting proxy.
The test omits projection, beam smearing and H I velocity recovery.

## Verification and scope

Grammar jobs [1894441](../iv_field_1894441/),
[1894444](../iv_field_1894444/) and [1894445](../iv_field_1894445/)
give changes for m11b of −0.04824 dex on the baseline grid,
−0.04674 in the larger box and −0.04663 on the finer grid. Only
m11b underwent these checks. The aperture remained fixed. The
periodic solver cannot establish accuracy at adaptive mesh boundaries.

Job 1894502 reproduced the [earlier table](../iv_check_1894476/response.csv)
byte for byte and checked gas speeds, effective counts and streaming
accelerations before reporting velocity moments. No new snapshots
were written. The [G451 test](../iv_field_1894441/g451.json) reports
no stars in either model at the common epoch and gives no D.

A future test should vary only the external field at fixed initial
disc and tidal gradients within each gravity model. Evolve the gas
and measure D from mock H I data without revealing the model.
Check whether the recovered change distinguishes QUMOND from the
Newtonian halo control before scaling up the cosmological sample.
