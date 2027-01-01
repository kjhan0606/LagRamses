# Does expansion account for the early gas response in G451?

The initial accelerations [overpredict the difference in gas loss](../g451_curvature_1908099/)
between QUMOND and Newtonian baryons by 16% in the initial G451 volume.
A uniform external field [reduces the loss](../g451_direction_response_1918904/)
relative to QUMOND alone. Both comparisons cover the first 11.57 Myr
after redshift 99. Grammar job 1919781 tests how much the predicted
response changes when we include expansion over the measured interval.
The predictions use no fitted coefficient.

## Calculation

Let $x=a/a_i$ and $u$ be the difference in density contrast.
The initial difference and its first time derivative vanish. Freeze
the gas density contrast at $\delta_i$ in the source. Keep the force
difference in the momentum equation and omit changes in the stress
and advection terms. Continuity and the Hubble drag on peculiar
momentum then give

$$
\ddot u + 2H\dot u=S(t)/x(t),\qquad
S(t)=-\nabla_{r_i}\cdot[(1+\delta_i)\Delta\mathbf g(t)] .
$$

The derivative uses distances at the initial epoch. At fixed comoving
position the physical gradient introduces the factor $1/x$. Integrating
the equation for $x^2\dot u$ gives

$$
u(t_f)=\int_{t_i}^{t_f} x(s) S(s)
\left[\int_s^{t_f}\frac{dt}{x(t)^2}\right]ds .
$$

We compare three prescriptions.

1. The quadratic prediction uses $S(t_i)(t_f-t_i)^2/2$.
2. The integral with $S(s)=S(t_i)$ holds the physical force fixed
   and includes the effects of expansion on distances and momentum.
3. With density contrast fixed, the physical Newtonian field scales as
   $x^{-2}$. We solve the periodic QUMOND equation again at each time
   sample on the original $256^3$ mesh. The imposed external field in
   the second experiment stays constant in physical units.

The [analysis](../../tools/g451_expanding_response.py) uses the measured
background from the output headers. Four and eight Gauss points give
a check on integration accuracy. We use the same initial gas masses as
the earlier comparison to convert the volume averages to fractional
changes. We check the target and the rms error of the quadratic result
against the archived measurements before reporting the new estimates.

## Interpretation and data

Compare signed errors at the target, rms residuals and the scatter after
subtracting the mean error. The primary sample consists of 302,137
overlapping translations matched within 0.05 spatial standard deviations
in both density contrast and net inflow per unit gas mass. The 0.01 and
0.10 selections check sensitivity. An improvement in the mean can
coexist with less accurate spatial variations. Gas motion, pressure
and changes in density can alter the evolving force. Agreement alone
cannot establish the cause of the residual or a preferred direction.

[Grammar registration](status.txt) and [scheduler check](preflight.json)
cover a single analysis with two CPUs, 12 GiB and a 20 minute limit.
The [unit checks](tests.txt) include an analytic matter dominated
background and an independent integration of peculiar momentum.
Preserve the step 160 snapshots of 1801899, 1891724 and 1909415
until evaluation. No new snapshots or backups are requested.
The script stored by Slurm matched [the submitted revision](revision.txt).
Registration provides no measurement of the correction.
