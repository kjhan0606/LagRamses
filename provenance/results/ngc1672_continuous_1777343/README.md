# Continuous NFW comparison for NGC 1672

Grammar 1777343 reconstructs all nine original halo predictions in each
of 15 baryon cases on the [384 grid](../ngc1672_outer_summary_1775523/).
The model inputs are 19.4 Mpc, M/L = 0.5, stellar mass 8.6075e10 solar
masses, stellar offsets ±0.15 dex and concentration offsets ±0.11 dex.
One halo must account for all three radii. No observed speeds enter.
The halo mass interval is 3.138e12 to 1.758e13 solar masses. This is a
chosen set of population model parameters, not a probability interval.

Let C be the middle log10 acceleration minus the interpolation between
the two endpoints in log radius. The log speed contrast is C/2 since
V² = Rg for the equivalent circular speed. The smallest maximum error
in log speed after independently adjusting a constant and a slope of
the difference is |C_Q - C_NFW|/4. The contrast weights annihilate
both adjustments and sum to two in absolute value. Equal residuals at
the endpoints with an equal and opposite middle residual attain the
bound. Actual gas motions need not follow these equivalent speeds.

## Interpolation error in the halo contrast

Use natural logs of halo mass and concentration multiplier. The NFW
function f(x) = ln(1+x) - x/(1+x) has logarithmic slope
A = x² / [(1+x)² f(x)] between zero and two. Its log derivative is
dA/dln x = A [2/(1+x) - A], between -4 and zero. For the upper sign
use x² > 2(1+x) f(x), obtained by differentiation from zero.

Within the stated mass interval the adopted log concentration has mass
slope between -0.11 and zero and second derivative at most 0.04.
The enclosed dark mass scales as M f(cR/R200)/f(c), with R200
proportional to M^(1/3). Since R < R200, its log slopes in the two
coordinates are between 1 - 2/3 - 0.22 and 1, and between 0 and 2.
This also gives monotonicity of speed. Bounds on the absolute second
derivatives of log dark acceleration are 4[(1/3+0.11)²+0.11²]+0.08
and 8. Adding positive baryonic acceleration adds at most a quarter
of the squared log slope to each bound. Thus 2 and 9 suffice.

Bilinear interpolation with log spacings h and k has absolute error
at most (2 h² + 9 k²)/8 in natural log total acceleration. Multiply
by 2/ln(10) for C. On the 512-interval grid this gives 3.42e-6 dex.
This estimate describes interpolation over halo parameters only.
Spatial resolution, molecular gas, inclination and the gravitational
boundary condition have separate effects. The speed bounds in this
first run use nearest grid points and first derivative bounds.
