# Continuous NFW freedom for the ten DDO 133 rings

Grammar 1755800 used 751cbaa. The [shell budget](../ddo133_shiftmass_1755793/README.md)
takes each photometrically assigned NFW profile as given. Here we
allow a single NFW profile per map anywhere inside the same offset
rectangle. Stellar offset spans ±0.15 dex and log concentration offset
spans ±0.11 dex. All ten radii must share both parameters. The score
is the maximum absolute speed difference from QUMOND divided ring by
ring by the published marginal errors. Neither observed speed values
nor a joint noise model enter the score.

## Bounding the minimum

Write F(x) = ln(1+x) − x/(1+x). Its logarithmic slope
p(x) = x²/[(1+x)² F(x)] falls from 2 toward 0. Indeed
d ln p/d ln x = 2/(1+x) − p < 0 because
x² − 2(1+x) F(x) starts at zero and has derivative
2[x − ln(1+x)] > 0. With y = cr/R200 < c the enclosed NFW mass
has log concentration derivative p(y) − p(c) > 0. At fixed
concentration offset its log mass derivative is
1 − p(y)/3 + [p(y) − p(c)] d ln c/d ln M.
The project concentration relation has slope at least −0.110,
so this derivative exceeds 1 − 2/3 − 0.220 > 0.

We split log halo mass into bins. At fixed concentration offset,
using the low mass for overshoot and the high mass for undershoot
bounds the score from below throughout each bin. Overshoot increases
and undershoot decreases with offset. Bisection brackets their
crossing or the optimal endpoint. Evaluating overshoot at the lower
bracket and undershoot at the upper one gives a conservative lower
bound for their maximum. Feasible profiles at mass grid points
supply upper bounds, checked by direct inversion of the stellar
relation. We rechecked the discrete classifications against the
shell budget and refined any ambiguous threshold.

## Results

At the published error scale the discrete nine choices per map
admit two P3 maps and zero Iorio maps. Continuous offsets admit
12 of 24 P3 maps and one of 24 Iorio maps. The other 35 maps
are excluded across the rectangle. No threshold remains unresolved.
At half or quarter errors all 48 maps exclude this pure NFW family.

All 13 reported feasible optima on the mass grid occur at the
high halo mass boundary (stellar offset −0.15 dex) with negative
concentration offsets. Four have stellar M/L 0.5 and nine have 0.7.
The single Iorio case has M/L 0.7, natural H I, extended light and
PA 0 degrees. Its minimum normalized mismatch lies between 0.9562
and 0.9576. The boundary solutions motivate testing the independent
mass calibration. They do not show that all feasible profiles sit
at this boundary.

These are correlated baryon maps of one galaxy. Allowing a search
inside the rectangle tests compatibility, without any prior weights.
Photometric bounds, assumed spherical geometry and the adopted
marginal error scale are conditional. A mismatch with this family
cannot exclude a halo reshaped by baryonic physics.

[Bounds and parameters](products/limits.csv) · [Counts](products_summary.txt)
